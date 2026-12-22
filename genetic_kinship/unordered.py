"""Compare joint transmission likelihoods over the three possible middle people."""
from functools import lru_cache
from itertools import permutations
from tempfile import TemporaryDirectory

from . import markers, model
from .inference import winners

# Letters index the sorted people, in template role order. The standard
# menu already covers both directions and both arm lengths for each centre.
ORDERS = ("ABC", "BAC", "ACB")


def graph_key(order, family):
    """Preserve observed identities and directions, ignoring latent vertex names."""
    fixed = dict(zip("ABC", map(ord, order)))
    hidden = sorted(set(family.parents()) - fixed.keys())
    # The standard menu has at most six latent vertices.
    def edges(labels):
        ids = {**fixed, **dict(zip(hidden, labels))}
        return tuple(sorted((ids[p], ids[c]) for p, c in family.edges))

    return min(edges(labels) for labels in permutations(range(len(hidden))))


@lru_cache(None)
def menu():
    """One representative and every ordered alias for each directed pedigree."""
    from genetic_network.pedigrees.families import families

    graphs = {}
    for order in ORDERS:
        for family in families():
            key = graph_key(order, family)
            graphs.setdefault(key, []).append((order, family))
    return tuple((group[0][0], group[0][1], tuple(o + "/" + f.name for o, f in group))
                 for group in graphs.values())


def score(data, people):
    if isinstance(people, str):
        raise ValueError("Supply three separate person identifiers")
    people = tuple(people)
    if (len(people) != 3 or not all(isinstance(p, str) and p.strip() for p in people)
            or len(set(people)) != 3 or data["calls"].ndim != 2 or data["calls"].shape[1] != 3):
        raise ValueError("Supply three distinct people in call column order")
    by_letter = dict(zip("ABC", sorted(people)))
    maps = markers.select(data)
    groups = {o: [] for o in ORDERS}
    entries = []
    for order, family, aliases in menu():
        a, b, c = (by_letter[k] for k in order)
        groups[order].append(family)
        entries.append(dict(model=aliases[0], template=family.name, a=a, b=b, c=c,
                            centered=int(len(aliases) == 1), aliases=",".join(aliases)))

    rows = []
    with TemporaryDirectory() as tmp:
        fn = model.engine(tmp)
        for mode, idx in maps.items():
            values = {}
            if len(idx):
                matrix = model.probabilities(data["ones"][idx], data["zeros"][idx])
                q = model.transitions(data["chrom"][idx], data["cm"][idx])
                calls = data["calls"][idx]
                for order, group in groups.items():
                    cols = [people.index(by_letter[k]) for k in order]
                    odds = model.emissions(matrix, calls[:, cols])
                    scores = model.fit(fn, odds, q, group)
                    values.update((order + "/" + k, v) for k, v in scores.items())
            top = winners(values)
            peak = max(values.values(), default=None)
            for entry in entries:
                name = entry["model"]
                rows.append(dict(markers=mode, view="joint", sites=len(idx), **entry,
                                 log_ratio=values.get(name, "NA"),
                                 loss=round(peak-values[name], 7) if values else "NA",
                                 best=int(name in top)))
    return rows, markers.audit(data, maps)

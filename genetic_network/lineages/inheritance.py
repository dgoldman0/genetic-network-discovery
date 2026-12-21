"""Check uniparental paths on the existing three-person pedigree templates."""
from itertools import product

from ..model import encode
from ..pedigrees.families import PAIRS, ROLES, families
from ..reconsider import pair


def assignments(parents, known):
    """Assign each unknown role once for the whole pedigree, including missing generations."""
    unknown = [x for x in parents if known.get(x, "?") == "?"]
    for choices in product("MF", repeat=len(unknown)):
        sex = {**known, **dict(zip(unknown, choices))}
        if all(len(pp) < 2 or sex[pp[0]] != sex[pp[1]] for pp in parents.values()):
            yield sex


def founders(parents, sex, system):
    """Trace modeled transmissions to their earliest represented carrier."""
    result = {}
    for child, pp in parents.items():
        if system == "Y" and sex[child] != "M":
            result[child] = None
            continue
        role = "M" if system == "Y" else "F"
        donor = next((p for p in pp if sex[p] == role), None)
        # A missing co-parent starts a distinct line in these outbred templates.
        result[child] = result[donor] if donor else child
    return result


def continuity(n, total):
    if not total:
        return "unresolved"
    if n == total:
        return "required"
    return "possible" if n else "excluded"


def assess(trio, systems, layer, times, findings):
    """Keep role, date and observation conflicts separate. Counts are not probabilities."""
    ids = dict(zip(ROLES, trio, strict=True))
    roles = {v: k for k, v in ids.items()}
    bounds = {r: (times[p].first, times[p].last) for r, p in ids.items() if times[p]}
    sex = {r: layer.births.get(p, {}).get("sex", "?") for r, p in ids.items()}
    required = []
    tests = {}
    for x, y in PAIRS:
        a, b = ids[x], ids[y]
        arm = layer.evidence.get(pair(a, b), {})
        if arm.get("evidence") == "parent_child":
            parent = arm["parent"]
            if parent == "unknown":
                required.append(((x, y), (y, x)))
            else:
                edge = (x, y) if roles[parent] == x else (y, x)
                required.append((edge,))
        for system in systems:
            tests[x, y, system] = findings[a, b, system]

    models, transmissions = [], []
    for model in families():
        parents = model.parents()
        fits = all(any(edge in model.edges for edge in choices) for choices in required)
        dates = "feasible" if len(bounds) == 3 else "incomplete"
        if not model.feasible(bounds):
            dates = "conflict"
        counts = dict.fromkeys(tests, 0)
        total = challenged = 0
        for assignment in assignments(parents, sex):
            total += 1
            roots = {s: founders(parents, assignment, s) for s in systems}
            conflict = False
            for (x, y, s), finding in tests.items():
                if roots[s][x] is not None and roots[s][x] == roots[s][y]:
                    counts[x, y, s] += 1
                    if finding == "conflict":
                        conflict = True
            challenged += conflict
        for (x, y, s), n in counts.items():
            path = continuity(n, total)
            finding = tests[x, y, s]
            transmissions.append(dict(model=model.name, a=ids[x], b=ids[y], system=s,
                                      transmission=path, evidence=finding,
                                      challenged=n if finding == "conflict" else 0))
        if not total or not fits:
            status = "role_conflict"
        elif dates == "conflict":
            status = "date_conflict"
        elif challenged == total:
            status = "challenged"
        else:
            status = "open"
        models.append(dict(model=model.name, dates=dates, parent_roles=int(fits),
                           assignments=total, challenged=challenged, status=status,
                           edges=encode(model.edges)))
    return models, transmissions

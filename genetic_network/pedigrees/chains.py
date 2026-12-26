"""Read-only search for missing pairs through one or more intermediaries."""
from collections import defaultdict, deque
from hashlib import sha256
from itertools import combinations, pairwise

from ..chronology import (NA, calendar, chain_mass, display, family_mass, forward,
                          inventory, kin, lag_likelihood, parent, reverse)
from ..model import encode, require
from ..reconsider import pair
from ..workflow import coords, SPAN
from .families import families
from .search import Layer
from .validation import TIERS

PATH = ("a b path intermediaries arms strengths lengths_cm weakest continuous_cm "
        "references joint_mass log_dates forward_mass reverse_mass").split() + SPAN
FIELDS = ("rank evidence_rank a b intermediaries shortest_paths disjoint weakest "
          "continuous_cm joint_mass log_dates endpoint_mass best_path").split()
_PATH_TIERS = (*reversed(TIERS), NA)


def shortest(layer, maximum=2, endpoints=None):
    """Breadth-first search with every equal-length predecessor, excluding held links."""
    require(maximum is None or (type(maximum) is int and maximum > 0),
            "Use a positive number of intermediaries or all")
    if endpoints:
        require(len(endpoints) == 2, "Supply two endpoints")
        a, b = endpoints
        require(not layer.held(layer.check(a,b)), "Identity hold")
        require(pair(a,b) not in layer.observed, "Existing comparison. Hide it to test recovery")
    roots = [endpoints[0]] if endpoints else sorted(layer.people)
    for root in roots:
        dist, pred = {root: 0}, defaultdict(list)
        todo = deque([root])
        while todo:
            u = todo.popleft()
            if maximum is not None and dist[u] > maximum:
                continue
            if endpoints and dist[u] >= dist.get(endpoints[1], len(layer.people)):
                continue
            for v in sorted(layer.adj[u]):
                if v not in dist:
                    dist[v] = dist[u]+1
                    todo.append(v)
                if dist[v] == dist[u]+1:
                    pred[v].append(u)
        for target in sorted(dist):
            if dist[target] < 2 or pair(root,target) in layer.observed:
                continue
            if (target != endpoints[1] if endpoints else root >= target):
                continue
            stack = [(target,)]
            while stack:
                suffix = stack.pop()
                if suffix[0] == root:
                    yield suffix
                    continue
                for x in reversed(pred[suffix[0]]):
                    if not any(layer.held(pair(x,y)) for y in suffix[1:]):
                        stack.append((x, *suffix))


def disjoint(paths):
    """Two paths share neither an interior person nor an intermediate edge."""
    seen = []
    for p in paths:
        inside = set(p[1:-1])
        if any(inside.isdisjoint(s) for s in seen):
            return True
        seen.append(inside)
    return False


def common(layer, path):
    """Keep a single witness and coordinate system all the way through."""
    current = None
    for x,y in pairwise(path):
        nxt = []
        for link in layer.links.get(pair(x,y), ()):
            source = layer.panel.link_maps.get(link)
            if current is None:
                if link.span.length >= layer.panel.minimum:
                    nxt.append((link.span, (link.ref,), source))
                continue
            for span, refs, group in current:
                if group != source:
                    continue
                inter = span.intersect(link.span, layer.panel.minimum)
                if inter:
                    nxt.append((inter, (*refs, link.ref), source))
        if not nxt:
            return None, ()
        current = nxt
    winner = min(current, key=lambda s: (-s[0].length, s[0], s[1]))
    return winner[:2]


def arm(layer, x, y, steps):
    k = pair(x,y)
    row = layer.evidence.get(k, {})
    label = row.get("evidence", "missing")
    links = layer.links.get(k, [])
    known = label in ("parent_child","recorded")
    strength = 4 if links and known else 3 if links else 2 if known or label == "screen_segment" else 1
    rule = kin(steps)
    if label == "parent_child":
        direction = row["parent"]
        rule = parent("unknown" if direction == "unknown" else "first" if x == direction else "second")
    kind = ("measured" if label == "missing" else label+"+measured") if links else label
    return kind, strength, str(max((l.span.length for l in links), default=NA)), rule


def describe(layer, path, times, steps):
    details = [arm(layer,a,b,steps) for a,b in pairwise(path)]
    kinds, strengths, lengths, rules = zip(*details)
    span, refs = common(layer, path)
    births = tuple(times[x] for x in path)
    p = chain_mass(births, rules)
    # Directional scenarios assign a single generation to every observed step.
    def descent(rule):
        if any(rule[0] not in r for r in rules if r != kin(steps)):
            return 0
        return display(chain_mass(births, (rule,)*len(rules)))
    return dict(a=path[0], b=path[-1], path=encode(path), intermediaries=len(path)-2,
                arms=encode(kinds), strengths=encode(strengths), lengths_cm=encode(lengths),
                weakest=min(strengths), continuous_cm=str(span.length if span else 0),
                references=encode(refs), joint_mass=display(p), log_dates=lag_likelihood(p,rules),
                forward_mass=descent(forward()), reverse_mass=descent(reverse(forward())),
                **coords(span))


def evidence_key(r):
    return (r["intermediaries"], -r["weakest"], -float(r["continuous_cm"]))


def priority(r):
    p = r["joint_mass"]
    return (*evidence_key(r), (1,0) if p == NA else (0,-p) if p else (2,0))


def _path_key(item):
    """Use validation to break ties only between routes for the same pair."""
    path, row = item
    return priority(row), _PATH_TIERS.index(row.get("weakest_validation", NA)), path


def order(rows, field, key):
    rows.sort(key=lambda r: (key(r),r["a"],r["b"]))
    last = None
    for i,r in enumerate(rows,1):
        value = key(r)
        if value != last:
            rank, last = i, value
        r[field] = rank


def search(layer, times, maximum=2, steps=3, endpoints=None, *, cache=None):
    """One row per open pair. Cache only within a fixed panel, calendar and arm set."""
    validation = layer.validation
    if validation is not None:
        cache = None
    arms = defaultdict(list)
    for path in shortest(layer,maximum,endpoints):
        if cache is not None and path in cache:
            row = cache[path]
        else:
            row = describe(layer,path,times,steps)
            if validation is not None:
                row.update(validation.annotate(path))
            if cache is not None:
                cache[path] = row
        arms[path[0],path[-1]].append((path,row))
    rows, routes = [], []
    for (a,b), choices in sorted(arms.items()):
        choices.sort(key=_path_key)
        best = choices[0][1]
        routes.extend(r for _,r in choices)
        rows.append(dict(a=a,b=b, intermediaries=best["intermediaries"],
                         shortest_paths=len(choices), disjoint=int(disjoint(p for p,_ in choices)),
                         weakest=best["weakest"], continuous_cm=best["continuous_cm"],
                         joint_mass=best["joint_mass"], log_dates=best["log_dates"],
                         endpoint_mass=display(chain_mass((times[a],times[b]), (kin(steps),))),
                         best_path=best["path"]))
        if validation is not None:
            rows[-1].update(weakest_validation=best["weakest_validation"],
                            prior_results=encode(validation.priors.get(pair(a,b), [])))
    order(rows,"evidence_rank",evidence_key)
    order(rows,"rank",priority)
    return rows,routes


def dated_trio(panel, records, dates, trio, tables):
    """Append calendar diagnostics without changing DNA-only winners or old fields."""
    births = {r["person"]:r for r in records if r["kind"] == "birth"}
    times, audit = calendar(panel.people, births, dates, panel.digest)
    observed = {role:times[x] for role,x in zip("ABC",trio,strict=True)}
    by_name = {m.name:m for m in families()}
    rows = []
    for r in tables["models"][0]:
        model = by_name[r["model"]]
        support = family_mass(model, observed)
        bounds = {x:(t.first,t.last) for x,t in observed.items() if t is not None}
        possible = model.feasible(bounds)
        require(support is None or bool(support) == possible, "Calendar model mismatch")
        rows.append(dict(model=model.name, joint_mass=display(support),
                         dates=int(possible), feasible=int(possible and r["roles"] and r["sex"])))
    summary = tables["summary"][0][0]
    summary["dated_feasible"] = sum(r["feasible"] for r in rows)
    summary["dated_possible_ac"] = encode(sorted({by_name[r["model"]].degrees()[2]
                                                  for r in rows if r["feasible"]}))
    tables["chronology"] = (rows,None)
    tables["calendar"] = ([r for r in inventory(times,audit) if r["person"] in trio],None)
    tables["summary"][0][0]["dates_sha256"] = sha256(encode(dates).encode()).hexdigest()
    return tables


def report(panel, *, records=(), state=None, hide=(), dates=(), maximum=2, steps=3, endpoints=None,
           validation=None, min_validation=None):
    layer = Layer(panel, records, state, hide, validation=validation, min_validation=min_validation)
    times, audit = calendar(panel.people, layer.births, dates, panel.digest)
    kin(steps)
    rows, routes = search(layer,times,maximum,steps,endpoints)
    summary = dict(release=panel.digest, evidence_sha256=sha256(encode(records).encode()).hexdigest(),
                   dates_sha256=sha256(encode(dates).encode()).hexdigest(), hidden=encode(hide),
                   endpoints=encode(endpoints), maximum=maximum if maximum else "all", steps=steps,
                   candidates=len(rows), paths=len(routes), disjoint=sum(r["disjoint"] for r in rows),
                   dated=sum(r["joint_mass"] != NA for r in rows))
    extra, candidates, paths = {}, FIELDS, PATH
    if layer.validation is not None:
        extra = layer.validation.tables(layer, summary)
        candidates = FIELDS + ["weakest_validation", "prior_results"]
        paths = PATH + ["validation", "weakest_validation"]
    return {**extra, "summary":([summary],None), "candidates":(rows,candidates), "paths":(routes,paths),
            "calendar":([r for r in inventory(times,audit) if r["person"] in layer.people],None)}

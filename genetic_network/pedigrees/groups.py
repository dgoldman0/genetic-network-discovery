"""Compare two disconnected groups using complete, quality-reviewed pair tables."""
import csv
from collections import deque
from hashlib import sha256
from itertools import combinations, product
from math import isfinite, log
from statistics import mean

from ..chronology import NA, calendar, display, inventory, kin, mass
from ..model import encode, label, require
from ..reconsider import pair
from .chains import arm
from .search import Layer

STATS = ("maximum", "mean_without_max", "mean_without_people")
BASE = ["mode", "a", "b", "cells", *STATS]


def connected_components(edges, nodes=()):
    """Deterministic union-find mapping each node to its lexicographically smallest root."""
    parent = {n: n for n in nodes}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b in edges:
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb
    return {x: find(x) for x in sorted(parent)}


def component(adj, start):
    seen = {start}
    todo = [start]
    while todo:
        for y in adj[todo.pop()]:
            if y not in seen:
                seen.add(y)
                todo.append(y)
    return tuple(sorted(seen))


def components(layer):
    unseen = set(layer.people)
    for x in sorted(layer.people):
        if x in unseen:
            group = component(layer.adj, x)
            unseen.difference_update(group)
            yield group


def split(layer, a, b):
    layer.check(a,b)
    left, right = component(layer.adj,a), component(layer.adj,b)
    require(b not in left, "Choose people in disconnected groups")
    return sorted((left,right), key=lambda g:(-len(g),g))


def rectangle(left, right, values):
    """Compare every cell once, including measured zeros. Higher means stronger."""
    require(left and right and len(set(left)|set(right)) == len(left)+len(right),
            "Repeated or missing group member")
    cells = {pair(a,b):values[pair(a,b)] for a,b in product(left,right)}
    require(all(isfinite(v) for v in cells.values()), "Nonfinite measurement")
    best = min(cells, key=lambda p:(-cells[p],p))
    rest = [v for k,v in cells.items() if k != best]
    others = [v for k,v in cells.items() if set(k).isdisjoint(best)]
    a,b = best if best[0] in left else best[::-1]
    return dict(a=a,b=b,cells=len(cells),maximum=cells[best],
                mean_without_max=mean(rest) if rest else NA,
                mean_without_people=mean(others) if others else NA)


def tree_dates(layer, times, a, b, steps=3):
    """Join two breadth-first trees by a single proposed untyped connection."""
    rule = kin(steps)
    edges = [(a,b,rule)]
    found = {a,b}
    todo = deque([a,b])
    while todo:
        x = todo.popleft()
        for y in sorted(layer.adj[x]):
            if y not in found:
                found.add(y)
                todo.append(y)
                edges.append((x,y,arm(layer,x,y,steps)[-1]))
    return dict(pair_mass=display(mass({a:times[a], b:times[b]},edges[:1])),
                tree_mass=display(mass({x:times[x] for x in sorted(found)},edges)),
                tree=encode([(x,y) for x,y,_ in edges]))


def substitutes(layer, left, right, covariates):
    """At most one matched subset per disjoint reference family."""
    def count(x):
        return int(covariates[x]["markers"])
    def block(x):
        return covariates[x]["family"]
    def match(x,y):
        return (covariates[x]["stratum"] == covariates[y]["stratum"]
                and max(count(x),count(y))*4 <= min(count(x),count(y))*5
                and abs(layer.panel.years[x]-layer.panel.years[y]) <= 200)
    blocked = {block(x) for x in (*left,*right)}
    for group in components(layer):
        if len(group) < len(right) or any(block(x) in blocked for x in group):
            continue
        free = set(group)
        selection = []
        for x in sorted(right,key=lambda x:(-count(x),x)):
            eligible = [y for y in free if match(x,y)]
            if not eligible:
                break
            y = min(eligible,key=lambda y:(abs(log(count(y)/count(x))),y))
            free.remove(y)
            selection.append(y)
        if len(selection) == len(right):
            if any(layer.held(pair(x,y)) for x,y in combinations((*left,*selection),2)):
                continue
            blocked.update(block(x) for x in group)
            yield tuple(sorted(selection))


def compare(layer, times, endpoints, measurements, covariates=None, steps=3):
    left,right = split(layer,*endpoints)
    require(not any(layer.held(pair(x,y)) for x,y in combinations((*left,*right),2)),
            "Identity hold in selected groups")
    require(measurements, "Missing pair measurements")
    if covariates is not None:
        require(covariates.keys() == layer.people and all(int(r["markers"]) > 0 and
                label(r["stratum"]) and label(r["family"]) for r in covariates.values()),
                "Expected covariates for every available person")
    choices = list(substitutes(layer,left,right,covariates)) if covariates is not None else []
    peers, results = [], []
    for mode, values in sorted(measurements.items()):
        require(all(pair(x,y) in values for x,y in product(left,right)), "Incomplete target rectangle")
        focal = rectangle(left,right,values)
        donors = []
        for group in choices:
            if not all(pair(x,y) in values for x,y in product(left,group)):
                continue
            record = rectangle(left,group,values)
            donors.append(record)
            peers.append(dict(mode=mode,group=encode(group),**record))
        ranks = {}
        for stat in STATS:
            comparable = [r[stat] for r in donors if r[stat] != NA]
            rank = NA
            if focal[stat] != NA and comparable:
                rank = 1+sum(v >= focal[stat] for v in comparable)
            ranks[stat+"_rank"] = rank
            ranks[stat+"_fraction"] = rank/(1+len(comparable)) if rank != NA else NA
        results.append(dict(mode=mode, left=len(left), right=len(right), **focal,
                            **tree_dates(layer,times,focal["a"],focal["b"],steps),
                            substitutes=len(donors), **ranks))
    return results, peers, [dict(side=name,person=x) for name,g in (("left",left),("right",right))
                            for x in g]


def report(panel, *, groups, measurements, covariates=None, records=(), state=None, hide=(),
           dates=(), steps=3):
    layer = Layer(panel,records,state,hide)
    times,audit = calendar(panel.people,layer.births,dates,panel.digest)
    inputs = {}
    def read(path, fields, kind):
        inputs[kind+"_sha256"] = sha256(path.read_bytes()).hexdigest()
        with path.open(encoding="utf8",newline="") as f:
            reader = csv.DictReader(f,delimiter="\t")
            require(reader.fieldnames == ["release",*fields.split()], "Unexpected columns in "+path.name)
            for r in reader:
                require(r["release"] == panel.digest, "Different evidence release")
                yield r
    scores = {}
    for r in read(measurements,"a b mode value","measurements"):
        values = scores.setdefault(label(r["mode"]),{})
        k = layer.check(r["a"],r["b"])
        v = float(r["value"])
        require(k not in values and isfinite(v), "Duplicate or nonfinite pair measurement")
        values[k] = v
    cov = None
    if covariates:
        cov = {}
        for r in read(covariates,"person family stratum markers","covariates"):
            require(r["person"] not in cov, "Duplicate covariates")
            cov[r["person"]] = r
    rows, peers, members = compare(layer,times,groups,scores,cov,steps)
    summary = dict(release=panel.digest, groups=encode(groups), hidden=encode(hide), steps=steps,
                   evidence_sha256=sha256(encode(records).encode()).hexdigest(),
                   dates_sha256=sha256(encode(dates).encode()).hexdigest(), **inputs)
    return {"summary":([summary],None), "members":(members,None), "groups":(rows,None),
            "peers":(peers,["group",*BASE]),
            "calendar":([r for r in inventory(times,audit) if r["person"] in layer.people],None)}

"""Find possible intermediaries and describe what two arms alone imply."""
from collections import defaultdict
from hashlib import sha256
from itertools import combinations, product

from ..chronology import date_intervals
from ..journal import snapshot
from ..model import encode, label, number, require
from ..reconsider import pair
from ..workflow import coords, SPAN
from .families import families, ROLES
from .validation import TIERS, Validation

FIELDS = "rank a b c ab bc measured known next left right".split() + SPAN
ARM = "side a b evidence markers detection copy parent source".split()
MODEL = "model degree_ab degree_bc degree_ac dates roles sex feasible".split()


class Layer:
    """A panel-bound, non-transitive index. Predictions are never inputs."""
    def __init__(self, panel, records=(), state=None, hide=(), *, validation=None, min_validation=None,
                 exclude_held=False):
        self.panel = panel
        require(type(exclude_held) is bool, "Expected a boolean identity policy")
        require(min_validation is None or (validation is not None and min_validation in TIERS),
                "Supply a validation file and a known minimum tier")
        self.people = set(panel.people) - panel.reserved
        self.births, self.evidence, self.links = {}, {}, defaultdict(list)
        self.hidden = set()
        for a, b in hide:
            self.check(a, b)
            self.hidden.add(pair(a, b))
        for r in records:
            require(r["release"] == panel.digest, "Different evidence release")
            label(r["source"])
            if r["kind"] == "birth":
                require(set(r)-{"sex"} == {"kind","person","release","source","early","late"}
                        and r.get("sex", "?") in {"M","F","?"},
                        "Unexpected birth fields")
                x, lo, hi = r["person"], r["early"], r["late"]
                require(x in self.people and x not in self.births and type(lo) is int
                        and type(hi) is int and lo <= hi, "Invalid birth record")
                self.births[x] = r
                continue
            require(r["kind"] == "arm" and set(r) == (set(ARM)-{"side"}) | {"release","kind"},
                    "Expected an observed arm")
            a, b = self.check(r["a"], r["b"])
            require((a, b) not in self.evidence and r["evidence"] in
                    {"hold", "lead", "screen_segment", "recorded", "parent_child"}, "Invalid arm")
            require(r["parent"] == "unknown" or (r["evidence"] == "parent_child"
                    and r["parent"] in (a,b)), "Invalid parent")
            require(r["markers"] is None or type(r["markers"]) is int and r["markers"] >= 0,
                    "Invalid marker count")
            require(r["detection"] is None or (type(r["detection"]) in (int, float)
                    and 0 <= number(r["detection"]) <= 1), "Invalid detection probability")
            label(r["copy"])
            self.evidence[a,b] = r
        self.holds = frozenset(k for k, r in self.evidence.items() if r["evidence"] == "hold")
        _, decisions = snapshot(state, panel)
        for link in [*panel.links, *(e for d in decisions.values() for e in d.links)]:
            k = pair(link.a, link.b)
            if set(k) <= self.people and not self.held(k):
                self.links[k].append(link)
        self.validation = None
        if validation is not None:
            self.validation = Validation(validation, self, records, decisions if state is not None else None,
                                         min_validation)
        for k in self.hidden:
            if not self.held(k):
                self.evidence.pop(k, None)
                self.links.pop(k, None)
        # Validate the complete release first. A person under review can
        # otherwise contribute through any number of unheld neighbors.
        if exclude_held:
            blocked = {x for k in self.holds for x in k}
            self.people.difference_update(blocked)
            for x in blocked:
                self.births.pop(x, None)
            tables = [self.evidence, self.links]
            if self.validation is not None:
                tables.extend((self.validation.pairs, self.validation.priors))
            for table in tables:
                for k in list(table):
                    if not blocked.isdisjoint(k):
                        del table[k]
        # Thresholds remove routes, never observations. Only deliberate masking
        # makes a previously observed endpoint comparison open for recovery.
        self.observed = self.evidence.keys() | self.links.keys()
        self.adj = {x: set() for x in self.people}
        for a,b in self.observed:
            if not self.held((a,b)) and (self.validation is None or self.validation.allows((a,b))):
                self.adj[a].add(b)
                self.adj[b].add(a)

    def check(self, a, b):
        require(a != b and {a,b} <= self.people, "Unknown, reserved or repeated person")
        return pair(a,b)

    def held(self, k):
        return k in self.holds

    def kind(self, k):
        return "measured" if k in self.links else self.evidence.get(k, {}).get("evidence", "missing")

    def candidate(self, a, b, c):
        ab, bc = pair(a,b), pair(b,c)
        if not {a,b,c} <= self.people or any(self.held(k) for k in (ab,bc,pair(a,c))):
            return None
        overlaps = []
        for x, y in product(self.links.get(ab, ()), self.links.get(bc, ())):
            common = x.span.intersect(y.span, self.panel.minimum)
            if common:
                overlaps.append((-common.length, common, x.ref, y.ref))
        length, span, left, right = min(overlaps, default=(0, None, "none", "none"))
        count = sum(k in self.links for k in (ab,bc))
        known = sum(b in self.adj[x] for x in (a,c))
        todo = [side for side,k in zip(("AB","BC"),(ab,bc)) if k not in self.links]
        action = "check_" + "_".join(todo) if todo else "compare_models"
        return (-count,-known,length), dict(a=a,b=b,c=c,ab=self.kind(ab),bc=self.kind(bc),
                   measured=count,known=known,next=action,left=left,right=right,**coords(span))

    def rank(self, *, via=None, between=None):
        require((via is None) != (between is None), "Choose a direction")
        if between is not None:
            a,c = between
            require(not self.held(self.check(a,c)), "Identity hold")
            paths = ((a,b,c) for b in self.people - {a,c})
        else:
            require(via == "*" or via in self.people, "Unknown or reserved intermediary")
            paths = ((a,b,c) for b in (self.people if via == "*" else [via])
                     for a,c in combinations(sorted(self.adj[b]),2) if c not in self.adj[a])
        rows = [row for path in paths if (row := self.candidate(*path)) is not None]
        last = None
        for i,(score, data) in enumerate(sorted(rows, key=lambda v: (v[0],v[1]["a"],v[1]["b"],v[1]["c"])), 1):
            if last != score:
                rank = i
                last = score
            yield dict(rank=rank, **data)

    def inspect(self, ids, *, dates=()):
        require(len(set(ids)) == len(ids) == 3 and set(ids) <= self.people, "Invalid trio")
        a,b,c = ids
        require(self.candidate(a,b,c) is not None, "Identity hold")
        roles = dict(zip(ids, ROLES))
        if dates:
            bounds = date_intervals(self.panel.people, self.births, dates, self.panel.digest, "birth")
            births = {roles[k]: bounds[k] for k in roles if k in bounds}
        else:
            births = {roles[k]: (r["early"],r["late"]) for k,r in self.births.items() if k in roles}
        arms, pc, directions = [], [], []
        for side, k in (("AB",pair(a,b)), ("BC",pair(b,c))):
            row = self.evidence.get(k, {})
            record = dict(side=side, a=k[0], b=k[1], evidence=row.get("evidence", self.kind(k)),
                          markers=row.get("markers"), detection=row.get("detection"), copy=row.get("copy"),
                          parent=row.get("parent"), source=row.get("source"))
            arms.append({k: "unknown" if v is None else v for k,v in record.items()})
            if row.get("evidence") == "parent_child":
                pc.append(frozenset(roles[x] for x in k))
                if row["parent"] != "unknown":
                    p = row["parent"]
                    directions.append((roles[p],roles[next(x for x in k if x != p)]))
        models = []
        for family in families():
            feasible_years = family.feasible(births)
            sex = {roles[x]: r.get("sex", "?") for x,r in self.births.items() if x in roles}
            compatible = all(len(pp) != 2 or sex.get(pp[0], "?") == "?" or
                             sex.get(pp[0]) != sex.get(pp[1]) for pp in family.parents().values())
            edges = set(map(frozenset, family.edges))
            allowed = set(pc) <= edges and set(directions) <= set(family.edges)
            x,y,z = family.degrees()
            models.append(dict(model=family.name,degree_ab=x,degree_bc=y,degree_ac=z,
                               dates=int(feasible_years), roles=int(allowed), sex=int(compatible),
                               feasible=int(feasible_years and allowed and compatible)))
        return arms, models


def report(panel, *, records=(), state=None, via=None, between=None, trio=None, hide=(), dates=()):
    records = list(records)
    hidden = list(hide)
    layer = Layer(panel, records, state, hidden)
    arms, models = [], []
    dates = list(dates)
    require(trio or not dates, "Only a trio has joint calendar constraints")
    if trio:
        require(via is None and between is None, "Choose a single search")
        arms, models = layer.inspect(trio, dates=dates)
        _, data = layer.candidate(*trio)
        rows = [dict(rank=1, **data)]
    else:
        rows = list(layer.rank(via=via, between=between))
    kinds = sorted({m["degree_ac"] for m in models if m["feasible"]})
    summary = dict(release=panel.digest, evidence_sha256=sha256(encode(records).encode()).hexdigest(),
                   hidden=encode(hidden), query=encode(trio or between or via),
                   candidates=len(rows), feasible=sum(m["feasible"] for m in models),
                   possible_ac=encode(kinds))
    if dates:
        summary["dates_sha256"] = sha256(encode(dates).encode()).hexdigest()
    return {"summary": ([summary],None), "candidates": (rows,FIELDS),
            "arms": (arms,ARM), "models": (models,MODEL)}

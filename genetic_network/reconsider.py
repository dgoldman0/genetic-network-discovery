"""Rank missing pairs and reconcile external checks without changing the network."""
from collections import defaultdict
from dataclasses import dataclass
from hashlib import sha256
from itertools import combinations, product
import re

from .journal import snapshot
from .model import encode, label, require
from .workflow import SPAN, coords


def pair(a, b):
    return tuple(sorted((a, b)))


@dataclass(frozen=True)
class Contact:
    person: str
    left: str
    right: str
    overlaps: tuple  # All positive intersections, longest first. References describe the first.

    @property
    def best(self):
        return self.overlaps[0] if self.overlaps else None


def signals(links, minimum, *, excluded=(), hidden=None):
    """Rebuild adjacency before scoring. A held-out pair cannot support other suggestions."""
    require(minimum > 0, "Positive overlap required")
    blocked = pair(*hidden) if hidden else None
    adjacent = defaultdict(lambda: defaultdict(set))
    for link in links:
        a, b = pair(link.a, link.b)
        if a in excluded or b in excluded or (a, b) == blocked:
            continue
        adjacent[a][b].add((link.span, link.ref))
        adjacent[b][a].add((link.span, link.ref))
    results = defaultdict(list)
    for witness, paths in sorted(adjacent.items()):
        for a, b in combinations(sorted(paths), 2):
            if b in adjacent[a]:
                continue
            matches = set()
            for (s, x), (t, y) in product(paths[a], paths[b]):
                common = s.intersect(t, minimum)
                if common:
                    matches.add((-common.length, common, x, y))
            if matches:
                _, _, left, right = min(matches)
            else:
                left, right = min(paths[a])[1], min(paths[b])[1]
            results[a, b].append(Contact(witness, left, right, tuple(m[1] for m in sorted(matches))))
    return dict(results)


def strength(contacts):
    lengths = [c.best.length for c in contacts if c.best]
    return len(lengths), max(lengths, default=0), len(contacts)


def ranked(found):
    return sorted(found, key=lambda p: (*(-x for x in strength(found[p])), p))


CATEGORIES = {"first", "second", "third", "unrelated", "ambiguous", "identity", "missing"}


def reconcile(categories):
    """Summarize the complete set of specified modes. Preserve exact labels separately."""
    calls = set(categories)
    require(calls <= CATEGORIES, "Unknown category")
    if "identity" in calls:
        return "identity"
    if not calls or "missing" in calls:
        return "missing"
    if "unrelated" in calls and calls & {"first", "second", "third"}:
        return "conflict"
    if "ambiguous" in calls:
        return "ambiguous"
    if calls == {"unrelated"}:
        return "unrelated"
    return "through_third" if "third" in calls else "close"


def specification(method, spec):
    label(method)
    require(isinstance(spec, dict) and set(spec) == {"version", "modes"}, "Invalid method specification")
    label(spec["version"])
    modes = spec["modes"]
    require(isinstance(modes, list) and modes and len({label(m) for m in modes}) == len(modes),
            "Expected distinct modes")
    return dict(method=method, version=spec["version"], modes=sorted(modes))


def request(panel, endpoints, method, spec):
    body = dict(release=panel.digest, build=panel.build, **specification(method, spec))
    a, b = endpoints
    require(a < b and {a, b}.isdisjoint(panel.reserved), "Invalid review pair")
    for side, who in zip(("a", "b"), endpoints, strict=True):
        p = panel.people[who]
        require(("source_id" in p) == ("source_assay" in p), "Incomplete source alias")
        body[side] = who
        body[side+"_assay"] = p["assay"]
        body[side+"_source"] = label(p.get("source_id", who))
        body[side+"_source_assay"] = label(p.get("source_assay", p["assay"]))
    require(body["a_source"] != body["b_source"], "Duplicate source identifier")
    return dict(request=sha256(encode(body).encode()).hexdigest(), **body)


def register(panel, records):
    """Index immutable observations. Keep old versions and reject conflicting duplicates."""
    index = {}
    for row in records:
        spec = dict(version=row["version"], modes=row["modes"])
        expected = request(panel, (row["a"], row["b"]), row["method"], spec)
        body = {k: v for k, v in row.items() if k not in ("source", "source_sha256", "calls")}
        require(body == expected, "Wrong review request, release or assay")
        label(row["source"])
        require(re.fullmatch("[a-f0-9]{64}", row["source_sha256"]), "Missing evidence digest")
        require(isinstance(row["calls"], dict) and set(row["calls"]) == set(expected["modes"]),
                "Incomplete mode inventory")
        for call in row["calls"].values():
            require(isinstance(call, dict) and set(call) == {"category", "raw"} and
                    call["category"] in CATEGORIES and label(call["raw"]), "Invalid returned call")
        require(index.setdefault(row["request"], row) == row, "Conflicting review returns")
    return index


def evaluate(panel, endpoints, methods, index):
    missing, calls = [], []
    for name, spec in sorted(methods.items()):
        task = request(panel, endpoints, name, spec)
        if task["request"] not in index:
            missing.append(task)
            calls.append("missing")
        else:
            calls.extend(v["category"] for v in index[task["request"]]["calls"].values())
    status = reconcile(calls)
    degree = calls[0] if status in ("close", "through_third") and len(set(calls)) == 1 else "none"
    return status, degree, missing


def review(panel, *, methods, state=None, records=(), limit=6):
    require(type(limit) is int and limit > 0, "Expected a positive review limit")
    require(isinstance(methods, dict) and methods, "Specify one or more external methods")
    for name, spec in methods.items():
        specification(name, spec)
    pending, decisions = snapshot(state, panel)
    links = panel.links + [link for decision in decisions.values() for link in decision.links]
    found = signals(links, panel.minimum, excluded=panel.reserved)
    index = register(panel, records)
    suggestions, witnesses, requests = [], [], []
    for rank, endpoints in enumerate(ranked(found), 1):
        a, b = endpoints
        contacts = found[endpoints]
        count, longest, total = strength(contacts)
        status, degree, missing = evaluate(panel, endpoints, methods, index)
        suggestions.append(dict(rank=rank, a=a, b=b, overlapping=count, longest_cm=longest,
                                contacts=total, status=status, unanimous_degree=degree))
        for c in contacts:
            witnesses.append(dict(a=a, b=b, contact=c.person, left=c.left, right=c.right,
                                  **coords(c.best)))
        if rank <= limit:
            requests.extend(dict(task, modes=encode(task["modes"])) for task in missing)
    history = [dict(row, modes=encode(row["modes"]), calls=encode(row["calls"]))
               for _, row in sorted(index.items())]
    summary = dict(release=panel.digest, methods=encode(methods), pending_surveys=len(pending),
                   suggestions=len(suggestions), selected=min(limit, len(suggestions)),
                   requests=len(requests), recorded=len(history))
    task_fields = ("request release build method version modes a a_assay a_source a_source_assay "
                   "b b_assay b_source b_source_assay").split()
    return {"summary": ([summary], None),
            "suggestions": (suggestions, "rank a b overlapping longest_cm contacts status unanimous_degree".split()),
            "witnesses": (witnesses, ["a", "b", "contact", "left", "right"] + SPAN),
            "requests": (requests, task_fields),
            "history": (history, task_fields + ["source", "source_sha256", "calls"])}

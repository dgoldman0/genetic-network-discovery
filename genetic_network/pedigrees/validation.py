"""Read release-bound pair reviews and derive cumulative tiers for chain search."""
from collections import Counter, defaultdict
from graphlib import TopologicalSorter, CycleError
from hashlib import sha256
from pathlib import Path
import re

from ..model import Span, decode, encode, label, require
from ..reconsider import pair

POLICY = "pair-support-v1"
TIERS = ("V0", "V1", "V2", "V3", "V4")
SENSITIVITY = {"markers", "chromosomes", "background"}
TESTS = SENSITIVITY | {"screen", "replay", "raw", "diploid", "replication"}
STATUSES = {"held", "unassessed", "review", "rejected", "retained"}
COVERAGE = "source assessment pairs eligible".split()
ASSESSMENTS = "a b status tier eligible reason sources checks review".split()


def fingerprint(obj):
    return sha256(encode(obj).encode()).hexdigest()


def _fields(record, names):
    require(isinstance(record, dict) and set(record) == set(names.split()), "Invalid pair validation fields")


def _distinct(values):
    require(isinstance(values, list) and all(isinstance(x, str) and label(x) for x in values)
            and len(set(values)) == len(values), "Expected unique validation identifiers")
    return set(values)


def _source(ref, artifacts):
    require(isinstance(ref, list) and len(ref) == 2 and label(ref[0]) in artifacts
            and label(ref[1]), "Unknown validation source")
    return artifacts[ref[0]]["sha256"], ref[1]


def _check(c, artifacts, layer, key):
    scope = c["scope"]
    _fields(c, "id scope test protocol version source depends libraries outcome detail" +
            (" link map_id span" if scope == "interval" else ""))
    require(scope in {"pair", "relationship", "direction", "interval"} and c["test"] in TESTS,
            "Unknown validation scope or test")
    for name in ("id", "protocol", "version", "detail"):
        label(c[name])
    _source(c["source"], artifacts)
    if scope == "interval":
        span = Span.parse(c["span"])
        require(any(link.ref == c["link"] and layer.panel.link_maps.get(link) == c["map_id"]
                    and link.span == span for link in layer.links.get(key, ())),
                "Unknown validation interval")
    require(c["outcome"] in {"pass", "fail", "pending", "sparse", "inconclusive", "no_hit"},
            "Unknown test outcome")
    libs = c["libraries"]
    if libs is not None:
        require(isinstance(libs, list) and len(libs) == 2 and all(_distinct(x) for x in libs)
                and set(libs[0]).isdisjoint(libs[1]), "Invalid library identities")
    return _distinct(c["depends"])


def _tier(row, artifacts, layer, key):
    """One primary comparison per review. Checks on other claims stay descriptive."""
    checks, graph = {}, {}
    require(isinstance(row["checks"], list), "Expected validation checks")
    for c in row["checks"]:
        require(isinstance(c, dict), "Expected a check object")
        deps = _check(c, artifacts, layer, key)
        name = c["id"]
        require(name not in checks, "Repeated validation check")
        checks[name], graph[name] = c, deps
    require(all(deps <= checks.keys() for deps in graph.values()), "Unknown validation dependency")
    try:
        order = list(TopologicalSorter(graph).static_order())
    except CycleError as exc:
        raise ValueError("Cyclic validation dependencies") from exc

    review = row["review"]
    if row["status"] in {"held", "unassessed"}:
        require(review is None, "Unexpected review for held or unassessed pair")
        return None
    _fields(review, "source reason primary used required independent supersedes")
    _source(review["source"], artifacts)
    label(review["reason"])
    if review["supersedes"] is not None:
        _source(review["supersedes"], artifacts)
    used, required = map(_distinct, (review["used"], review["required"]))
    primary, independent = review["primary"], review["independent"]
    require(required <= used <= checks.keys(), "Unknown or omitted required check")
    require(all(checks[n]["test"] in SENSITIVITY for n in required),
            "Only sensitivity tests can be required for robustness")
    require(primary is None or (primary in checks and primary not in used
            and checks[primary]["test"] == "screen" and checks[primary]["scope"] == "pair"),
            "Invalid primary screen")
    require(independent is None or (independent in used and checks[independent]["test"] == "replication"),
            "Unknown independent replication")
    if primary is None:
        require(not used, "Checks require a primary screen")
        return "V0" if row["status"] == "retained" else None

    # A positive result cannot inherit credit through a failed or unreviewed dependency.
    admitted = used | {primary}
    passed = set()
    for name in order:
        if name not in admitted:
            continue
        c = checks[name]
        require(c["scope"] == "pair" and graph[name] <= admitted and
                (not graph[name] if name == primary else primary in graph[name]),
                "Check does not address the selected primary screen")
        if c["outcome"] == "pass" and graph[name] <= passed:
            passed.add(name)
    if row["status"] != "retained":
        return None
    require(primary in passed, "A retained primary screen must pass")
    if independent is not None:
        # The publisher must additionally review aliases and independence of acquisition.
        originals = admitted - {independent}
        require(all(independent not in graph[n] for n in originals),
                "An earlier check depends on the replication")
        require(all(checks[n]["libraries"] is not None for n in admitted),
                "Unknown libraries cannot establish independence")
        original = {lib for n in originals for libs in checks[n]["libraries"] for lib in libs}
        require(all(original.isdisjoint(libs) for libs in checks[independent]["libraries"]),
                "Replication reuses original libraries")
    kinds = {checks[n]["test"] for n in passed}
    if "replay" not in kinds:
        return "V0"
    if not required <= passed or len(kinds & SENSITIVITY) < 2:
        return "V1"
    if not kinds & {"raw", "diploid"}:
        return "V2"
    return "V4" if independent in passed else "V3"


class Validation:
    """Validate the entire input before removing hidden comparisons from the report."""
    def __init__(self, path, layer, records, decisions, minimum):
        data = Path(path).read_bytes()
        self.digest = sha256(data).hexdigest()
        self.minimum = minimum
        lines = iter(data.decode("utf8").splitlines())
        head = decode(next(lines, "null"))
        _fields(head, "kind schema policy release evidence_sha256 state_sha256 artifacts")
        require(head["kind"] == "validation" and type(head["schema"]) is int and head["schema"] == 1
                and head["policy"] == POLICY, "Unsupported validation policy or schema")
        self.state = None if decisions is None else fingerprint(
            [[k, d.evidence] for k, d in sorted(decisions.items())])
        require(head["release"] == layer.panel.digest and head["evidence_sha256"] == fingerprint(records)
                and head["state_sha256"] == self.state, "Different validation panel, evidence or register")
        artifacts = head["artifacts"]
        require(isinstance(artifacts, dict), "Expected source artifacts")
        for name, info in artifacts.items():
            _fields(info, "revision sha256")
            require(label(name) and label(info["revision"]) and re.fullmatch("[0-9a-f]{64}", info["sha256"]),
                    "Invalid source artifact")
        expected = layer.evidence.keys() | layer.links.keys()
        self.pairs, self.priors = {}, defaultdict(list)
        seen, prior_ids = set(), set()
        for line in lines:
            row = decode(line)
            require(isinstance(row, dict), "Expected a validation object")
            k = layer.check(row["a"], row["b"])
            require(k == (row["a"], row["b"]), "Expected ordered validation pair")
            if row["kind"] == "prior":
                _fields(row, "kind a b test outcome source")
                ref = _source(row["source"], artifacts)
                identity = k, label(row["test"]), ref
                require(k not in expected and identity not in prior_ids and label(row["outcome"]),
                        "Repeated prior result or observed comparison")
                prior_ids.add(identity)
                if k not in layer.hidden:
                    self.priors[k].append(row)
                continue
            _fields(row, "kind a b status arm links sources checks review")
            require(row["kind"] == "pair" and k in expected and k not in seen, "Unknown or repeated pair")
            seen.add(k)
            require(row["status"] in STATUSES and (row["status"] == "held") == layer.held(k),
                    "Validation status or hold mismatch")
            require(row["arm"] == layer.evidence.get(k, {}).get("source") and
                    row["links"] == sorted(link.ref for link in layer.links.get(k, ())),
                    "Mismatched arm or link reference")
            refs = row["sources"]
            require(isinstance(refs, list) and refs and
                    len({_source(s, artifacts) for s in refs}) == len(refs), "Invalid pair provenance")
            tier = _tier(row, artifacts, layer, k)
            if k not in layer.hidden or layer.held(k):
                self.pairs[k] = dict(row, tier=tier)
        require(seen == expected, "Incomplete validation coverage")

    def allows(self, key):
        r = self.pairs[key]
        return r["status"] != "held" and (self.minimum is None or
            (r["tier"] is not None and TIERS.index(r["tier"]) >= TIERS.index(self.minimum)))

    def annotate(self, path):
        steps = [self.pairs[pair(a, b)] for a, b in zip(path, path[1:])]
        values = [r["tier"] or r["status"] for r in steps]
        weakest = min(values) if all(r["tier"] for r in steps) else "NA"
        return dict(validation=encode(values), weakest_validation=weakest)

    def tables(self, layer, summary):
        rows, counts = [], defaultdict(Counter)
        reasons = Counter()
        for k, r in sorted(self.pairs.items()):
            eligible = int(self.allows(k))
            assessment = r["tier"] or r["status"]
            if not eligible:
                reasons[assessment] += 1
            for source in {s[0] for s in r["sources"]}:
                counts[source, assessment].update(pairs=1, eligible=eligible)
            rows.append(dict(a=k[0], b=k[1], status=r["status"], tier=r["tier"] or "NA",
                             eligible=eligible, reason=(r["review"] or {}).get("reason", "NA"),
                             sources=encode(r["sources"]), checks=encode(r["checks"]),
                             review=encode(r["review"])))
        coverage = [dict(source=s, assessment=a, **n) for (s, a), n in sorted(counts.items())]
        sizes, unseen = [], set(layer.people)
        while unseen:
            stack, size = [unseen.pop()], 0
            while stack:
                node = stack.pop()
                size += 1
                for other in layer.adj[node]:
                    if other in unseen:
                        unseen.remove(other)
                        stack.append(other)
            sizes.append(size)
        summary.update(validation_policy=POLICY, validation_sha256=self.digest,
                       state_sha256=self.state or "NA", min_validation=self.minimum or "none",
                       eligible_pairs=sum(r["eligible"] for r in rows), excluded=encode(reasons),
                       components=len(sizes), isolates=sizes.count(1), largest_component=max(sizes, default=0))
        return {"assessments": (rows, ASSESSMENTS), "coverage": (coverage, COVERAGE)}

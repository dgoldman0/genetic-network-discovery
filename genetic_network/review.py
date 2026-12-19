"""Reproduce the original reserved-marker test on already measured public tracts."""
from dataclasses import dataclass
import re

from .model import Link, Span, label, number, require

FIELDS = ("in_n", "in_tv", "in_diff", "in_diff_tv", "out_n", "out_tv", "out_diff", "out_diff_tv")
PROTOCOL = "reserved-autosomal-ibd1-v1"


def decide(observations):
    require(set(observations) == set(FIELDS), "Expected all reserved counts")
    c = {k: number(observations[k]) for k in FIELDS}
    for side in ("in_", "out_"):
        n, tv, diff, diff_tv = (c[side+k] for k in ("n", "tv", "diff", "diff_tv"))
        require(n == int(n) and tv == int(tv) and 0 <= tv <= n, "Invalid marker totals")
        require(0 <= diff_tv <= tv and 0 <= diff-diff_tv <= n-tv, "Invalid mismatch totals")
    if (c["in_n"] < 30 or c["in_tv"] < 6 or c["out_n"] < 300 or c["out_tv"] < 60
            or not c["out_diff"] or not c["out_diff_tv"]):
        return "sparse"
    all_sites = 10*c["in_diff"]*c["out_n"] < 9*c["out_diff"]*c["in_n"]
    tv_sites = c["in_diff_tv"]*c["out_tv"] < c["out_diff_tv"]*c["in_tv"]
    return "pass" if all_sites and tv_sites else "fail"


def tract(row, build):
    require(set(row) == {"segment", "span", "check", "audit"}, "Invalid tract record")
    label(row["segment"])
    s = Span.parse(row["span"])
    require(s.chrom <= 22 and s.length >= 12, "Ineligible autosomal tract")
    if build == "GRCh37":
        for c, a, b in ((6, 25000000, 35000000), (8, 7000000, 13000000)):
            require(c != s.chrom or s.end_bp < a or s.start_bp > b, "Masked region")
    return s, decide(row["check"]), decide(row["audit"])


@dataclass(frozen=True)
class Decision:
    result: str
    links: tuple
    evidence: dict
    whole_pair: bool = False


def assess(panel, data):
    require(set(data) == {"request", "source", "source_sha256", "build", "origin", "target",
                          "origin_assay", "target_assay", "protocol", "complete", "tracts"},
            "Invalid evidence record")
    proposal = panel.candidates[data["request"]]
    require(data["protocol"] == PROTOCOL and data["complete"] is True, "Incomplete or wrong protocol")
    label(data["source"])
    require(re.fullmatch("[a-f0-9]{64}", data["source_sha256"]), "Missing measurement digest")
    require(data["build"] == panel.build, "Genome build mismatch")
    for side in ("origin", "target"):
        who = getattr(proposal, side)
        require(data[side] == who and data[side+"_assay"] == panel.people[who]["assay"],
                "Person or assay mismatch")
    require(isinstance(data["tracts"], list), "Expected list of measured tracts")
    segments, spans, passed = set(), set(), []
    status = "no_tract"
    for row in data["tracts"]:
        interval, check, audit = tract(row, panel.build)
        require(row["segment"] not in segments and interval not in spans, "Repeated tract")
        segments.add(row["segment"])
        spans.add(interval)
        if check == audit == "pass":
            passed.append(Link(proposal.origin, proposal.target, interval,
                               data["request"] + "/" + row["segment"]))
        elif "fail" in (check, audit):
            status = "fail"
        elif status == "no_tract":
            status = "sparse"
    return Decision("pass" if passed else status, tuple(passed), data)

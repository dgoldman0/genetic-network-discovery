"""Bind complete autosomal pair measurements to a release, independently of a window."""
from dataclasses import replace
from hashlib import sha256

from .model import Span, decode, encode, number, require
from .review import FIELDS, PROTOCOL, assess, protocol_minimum


def pair_key(p):
    return tuple(sorted((p.origin, p.target)))


def identity(panel, p, *, protocol=PROTOCOL):
    protocol_minimum(protocol)
    a, b = pair_key(p)
    return dict(scope="whole_pair", release=panel.digest, protocol=protocol, build=panel.build,
                a=a, a_assay=panel.people[a]["assay"], b=b, b_assay=panel.people[b]["assay"])


def filename(panel, p, *, protocol=PROTOCOL):
    return sha256(encode(identity(panel, p, protocol=protocol)).encode()).hexdigest()+".json"


def evaluate(panel, request, text, *, protocol=PROTOCOL):
    """Validate a complete file before converting it to the ordinary review format."""
    p = panel.candidates[request]
    data = decode(text)
    expected = identity(panel, p, protocol=protocol)
    require(isinstance(data, dict) and set(data) == set(expected) | {"complete", "source", "tracts"},
            "Invalid whole-pair observation")
    for k, value in expected.items():
        require(data[k] == value, f"Wrong {k} for {p.origin} and {p.target}")
    receipt = dict(request=request, source=data["source"], source_sha256=sha256(text.encode()).hexdigest(),
                   build=panel.build, protocol=protocol, origin=p.origin, target=p.target,
                   origin_assay=panel.people[p.origin]["assay"], target_assay=panel.people[p.target]["assay"],
                   complete=data["complete"], tracts=data["tracts"])
    return replace(assess(panel, receipt, protocol=protocol), whole_pair=True)


def stored_decision(panel, payload, *, protocol=PROTOCOL):
    if set(payload) == {"request", "observation"}:
        return evaluate(panel, payload["request"], payload["observation"], protocol=protocol)
    return assess(panel, payload, protocol=protocol)


def check_previous(previous, survey):
    """A complete survey must retain every earlier measured interval and its counts."""
    def measurements(d):
        return {(Span.parse(t["span"]), tuple(number(t[vote][k]) for vote in ("check","audit")
                                             for k in FIELDS)) for t in d.evidence["tracts"]}

    entire = measurements(survey)
    for old in previous:
        require(measurements(old) <= entire, "Survey conflicts with an earlier window result")


def resolved(panel, decisions):
    """Only full surveys can retire unissued nominations for the same pair."""
    pairs = {pair_key(panel.candidates[k]) for k,d in decisions.items() if d.whole_pair}
    if not pairs:
        return decisions.keys()
    return decisions.keys() | {k for k,p in panel.candidates.items() if pair_key(p) in pairs}

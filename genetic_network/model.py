"""Portable, release-bound public measurements. Coordinates are inclusive in bp."""
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from hashlib import sha256
import json
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def number(x):
    try:
        n = Decimal(str(x))
    except InvalidOperation as e:
        raise ValueError(f"Invalid number {x!r}") from e
    require(n.is_finite(), "Nonfinite measurement")
    return n


def label(x):
    require(isinstance(x, str) and x.strip() and x.isprintable(), f"Invalid label {x!r}")
    return x


def encode(obj):
    return json.dumps(obj, ensure_ascii=False, sort_keys=True, allow_nan=False, separators=(",", ":"))


def unique(items):
    obj = dict(items)
    require(len(obj) == len(items), "Repeated JSON key")
    return obj


def decode(text):
    return json.loads(text, object_pairs_hook=unique)


@dataclass(frozen=True, order=True)
class Span:
    chrom: int
    start_bp: int
    end_bp: int
    start_cm: Decimal
    end_cm: Decimal

    @classmethod
    def parse(cls, values):
        c, x, y, a, b = values
        require(all(type(v) is int for v in (c, x, y)) and c > 0 and 0 < x < y, "Invalid coordinates")
        a, b = number(a), number(b)
        require(0 <= a < b, "Invalid genetic interval")
        return cls(c, x, y, a, b)

    @property
    def length(self):
        return self.end_cm - self.start_cm

    def values(self):
        return [self.chrom, self.start_bp, self.end_bp, str(self.start_cm), str(self.end_cm)]

    def intersect(self, other, minimum):
        if self.chrom != other.chrom:
            return None
        x, y = max(self.start_bp, other.start_bp), min(self.end_bp, other.end_bp)
        a, b = max(self.start_cm, other.start_cm), min(self.end_cm, other.end_cm)
        if x < y and b - a >= minimum:
            return Span(self.chrom, x, y, a, b)
        return None


@dataclass(frozen=True)
class Link:
    a: str
    b: str
    span: Span
    ref: str


@dataclass(frozen=True)
class Proposal:
    request: str
    origin: str
    target: str
    span: Span
    source: str
    seeds: tuple
    peers: int | None


@dataclass(frozen=True)
class Entry:
    seed: str
    a: str
    b: str
    origin: str
    span: Span


class Panel:
    """One public release. Distinct assay records use explicit, stable identifiers."""
    def __init__(self, records):
        header, *data = records
        require(header["kind"] == "panel" and header["schema"] == 1, "Unknown panel format")
        self.name = label(header["name"])
        self.build = label(header["build"])
        self.minimum = number(header["min_cm"])
        require(self.minimum > 0, "Invalid minimum overlap")
        self.digest = sha256("".join(encode(r)+"\n" for r in records).encode()).hexdigest()
        self.people, self.years, self.candidates = {}, {}, {}
        self.modern, self.roots, self.reserved = set(), set(), set()
        self.links, self.entries = [], []
        self.link_sources = {}
        self.link_maps = {}
        for r in data:
            if r["kind"] == "person":
                who = label(r["id"])
                require(who not in self.people, "Duplicate historical person")
                for k in ("date", "assay", "review"):
                    label(r[k])
                self.people[who] = r
                self.years[who] = number(r["mean_ce"])
                require(type(r["root"]) is bool and type(r["reserved"]) is bool, "Invalid policy")
                if r["root"]:
                    self.roots.add(who)
                if r["reserved"]:
                    self.reserved.add(who)
            if r["kind"] == "participant":
                who = label(r["id"])
                require(who not in self.modern, "Duplicate modern participant")
                self.modern.add(who)
        require(self.people and not self.modern.intersection(self.people), "Invalid person register")
        require(not self.reserved.intersection(self.roots), "Reserved root")
        seeds, entries, pairs, links = {}, set(), set(), set()
        for r in data:
            k = r["kind"]
            if k in ("person", "participant"):
                continue
            span = Span.parse(r["span"])
            if k == "entry":
                e = Entry(label(r["seed"]), r["a"], r["b"], r["origin"], span)
                require(e.a != e.b and {e.a, e.b} <= self.modern and e.origin in self.people,
                        "Unregistered entry")
                key = (e.a, e.b, span)
                require(e not in entries and seeds.setdefault(e.seed, key) == key, "Ambiguous entry")
                self.entries.append(e)
                entries.add(e)
            elif k == "link":
                link = Link(r["a"], r["b"], span, label(r["ref"]))
                require(link.a != link.b and {link.a, link.b} <= self.people.keys(), "Unknown link")
                identity = (*sorted((link.a, link.b)), span)
                require(identity not in links, "Repeated supported segment")
                links.add(identity)
                self.links.append(link)
                map_id = r.get("map_id")
                if map_id is not None:
                    map_id = label(map_id)
                self.link_sources[link] = r.get("network")
                self.link_maps[link] = map_id if map_id is not None else r.get("network")
            elif k == "proposal":
                a, b = r["origin"], r["target"]
                require(a != b and {a,b} <= self.people.keys() and self.years[a] >= self.years[b],
                        f"Invalid or forward-dated request {a}, {b}")
                key = (*sorted((a, b)), span)
                require(key not in pairs, "Repeated pair and window")
                pairs.add(key)
                peers = r["peers"]
                require(peers is None or (type(peers) is int and peers >= 0), "Invalid peer count")
                require(isinstance(r["seeds"], list), "Invalid list of starts")
                request = sha256((self.digest + encode(r)).encode()).hexdigest()
                self.candidates[request] = Proposal(request, a, b, span, label(r["source"]),
                                                    tuple(map(label, r["seeds"])), peers)
            else:
                raise ValueError(f"Unknown record type {k}")

    @classmethod
    def read(cls, path):
        return cls([decode(line) for line in Path(path).read_text(encoding="utf-8").splitlines()])

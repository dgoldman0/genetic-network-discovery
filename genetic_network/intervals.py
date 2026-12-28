"""Screen people and distinguish measured links from their regional candidate intervals."""
from bisect import bisect_left, bisect_right
from collections import Counter
from dataclasses import dataclass
from numbers import Integral

from .identity import Registry, _rows
from .model import Link, Span, decode, label, number, require
from .reconsider import pair


def review_class(review):
    """Classify a source annotation without overriding any identity decision."""
    if review == "none":
        return "none"
    if review in ("Pass", "MERGE_PASS"):
        return "pass"
    tags = label(review).split(",")
    if len(set(tags)) == len(tags) and set(tags) <= {"mt_unknown", "X_unknown", "damage_unknown"}:
        return "damage_unknown" if "damage_unknown" in tags else "lineage_unknown"
    return "other"


@dataclass(frozen=True)
class Measurement:
    """The original inclusive span and source map, including the pair review."""
    link: Link
    network: str
    map_id: str
    build: str
    status: str
    tier: str | None
    has_regional_screen: bool

    def span_on(self, map_id):
        require(map_id == self.map_id, "Different genetic maps")
        return self.link.span


@dataclass(frozen=True)
class MarkerAxis:
    """One chromosome of a target map in physical order, with one-based positions."""
    build: str
    map_id: str
    chrom: int
    positions_bp: tuple

    def __post_init__(self):
        positions = tuple(self.positions_bp)
        require(label(self.build) and label(self.map_id) and type(self.chrom) is int
                and self.chrom > 0, "Invalid target map")
        require(all(isinstance(p, Integral) and not isinstance(p, bool) and p > 0 for p in positions)
                and all(a <= b for a, b in zip(positions, positions[1:])),
                "Expected ordered, one-based base pair positions")
        object.__setattr__(self, "positions_bp", positions)

    def within(self, measurement):
        """Select target markers inside inclusive physical bounds. Never translate cM."""
        span = measurement.link.span
        require(self.build == measurement.build and self.chrom == span.chrom,
                "Different genome build or chromosome")
        return slice(bisect_left(self.positions_bp, span.start_bp),
                     bisect_right(self.positions_bp, span.end_bp))


class IntervalRelease:
    """Read the inventory, identity decisions, maps, relationships and regional screens."""

    def __init__(self, folder, *, collection):
        self.registry = reg = Registry(folder, collection=collection)
        self.panel = panel = reg.layer.panel
        maps = {}
        for row in _rows(reg.read_file("maps.tsv"), "source map_id"):
            name = label(row["source"])
            require(name not in maps, "Duplicate map declaration")
            maps[name] = label(row["map_id"])
        require(maps and maps == reg.maps, "Map declarations disagree with graph")
        links, active = {}, {}
        for link in panel.links:
            owner = panel.link_sources[link]
            map_id = panel.link_maps[link]
            require(owner in maps and maps[owner] == map_id and link.ref not in links,
                    "Unknown map, mismatched owner or repeated link reference")
            require(pair(link.a, link.b) not in reg.layer.holds, "Measured link on held pair")
            for who in (link.a, link.b):
                require(active.setdefault(who, map_id) == map_id, "Conflicting active maps")
            links[link.ref] = link
        self.relationships = list(_rows(reg.read_file("context/merged/relationships.tsv"),
                                        "release a b relationship"))
        for row in self.relationships:
            require(row["release"] == reg.release and row["a"] != row["b"]
                    and {row["a"], row["b"]} <= panel.people.keys(), "Invalid relationship")
        self.regional_records, self.selected = self._regional(links)

    def _regional(self, links):
        reg, panel = self.registry, self.panel
        lines = iter(reg.read_file("context/merged/regional_intervals.jsonl").splitlines())
        header = decode(next(lines, "null"))
        require(isinstance(header, dict), "Missing regional interval header")
        require(header["kind"] == "regional_intervals" and header["schema"] == 1
                and header["policy"] == "regional-intervals-v1" and header["build"] == panel.build
                and header["release"] == reg.release
                and header["validation_sha256"] == reg.layer.validation.digest,
                "Different regional interval release, build or validation")
        records, selected = [], set()
        counts, relations = Counter(), Counter()
        for line in lines:
            row = decode(line)
            ref = row["ref"]
            link = links.get(ref)
            key = row["a"], row["b"]
            require(row["kind"] == "pair" and ref not in selected and link is not None
                    and key == pair(link.a, link.b) and key not in reg.layer.holds
                    and row["network"] == panel.link_sources[link]
                    and row["map_id"] == panel.link_maps[link]
                    and Span.parse(row["selected"]["span"]) == link.span,
                    "Regional selection does not identify a unique measured link")
            review = reg.layer.validation.pairs.get(key)
            if review is not None:
                require(row["pair_status"] == review["status"], "Regional pair review mismatch")
            contained = 0
            for iv in row["intervals"]:
                chrom, start, end = iv["chrom"], number(iv["start_cm"]), number(iv["end_cm"])
                # A source map may start below zero. Keep its original coordinates.
                require(type(chrom) is int and chrom > 0 and start < end, "Invalid regional interval")
                match = (chrom == link.span.chrom and start <= link.span.start_cm
                         and end >= link.span.end_cm)
                relation = ("contains_selected" if match else
                            "same_chromosome" if chrom == link.span.chrom else "other_chromosome")
                require(iv["relation"] == relation and (iv["support"] == "selected_window" if match
                        else iv["support"] in {"baseline_only", "recurrent_window", "below_threshold"}),
                        "Incorrect regional selection label")
                counts[iv["support"]] += 1
                relations[iv["relation"]] += 1
                contained += match
            require(contained == 1, "Missing or ambiguous selected window")
            selected.add(ref)
            records.append(row)
        require(len(records) == header["pairs"] and sum(counts.values()) == header["intervals"]
                and dict(counts) == header["support"] and dict(relations) == header["relation"],
                "Regional interval counts disagree")
        return records, frozenset(selected)

    def screen(self, roster, *, reviews=("none",)):
        """Return eligible primary row indices by genetic ID with the original screen reasons."""
        require(not isinstance(reviews, str), "Supply a collection of review classes")
        reviews = frozenset(reviews)
        require(reviews <= {"none", "pass", "lineage_unknown", "damage_unknown"},
                "Unknown review class")
        roster = tuple(roster)
        selection = self.registry.screen([(r["genetic_id"], r["master_id"]) for r in roster])
        index = {}
        for i in selection.indices:
            row = roster[i]
            gid = row["genetic_id"]
            if row["role"] == "PRIMARY" and review_class(self.panel.people[gid]["review"]) in reviews:
                index[gid] = i
        return index, selection

    def regional(self, eligible, *, map_id):
        """Yield regional records on one declared map with both endpoints admitted."""
        require(map_id in self.registry.maps.values(), "Unknown genetic map")
        people = self.registry.layer.people.intersection(eligible)
        for row in self.regional_records:
            if row["map_id"] == map_id and row["a"] in people and row["b"] in people:
                yield row

    def measured(self, eligible, *, additional_only=False):
        """Yield one record per measured link. Omit held people even for a raw input roster."""
        panel = self.panel
        people = self.registry.layer.people.intersection(eligible)
        for link in panel.links:
            if link.a not in people or link.b not in people:
                continue
            selected = link.ref in self.selected
            if additional_only and selected:
                continue
            review = self.registry.layer.validation.pairs[pair(link.a, link.b)]
            yield Measurement(link, panel.link_sources[link], panel.link_maps[link], panel.build,
                              review["status"], review["tier"], selected)

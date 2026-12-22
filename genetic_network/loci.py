"""Inventory historical chromosome intervals and their possible carriers, read only."""
import argparse
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
import sqlite3

from . import __version__
from .chronology import NA, calendar, inventory, read_dates
from .model import Panel, Span, decode, encode, label, number, require
from .pedigrees.search import Layer
from .workflow import SPAN, coords, export


INTERVAL = "basis source a b ref relationship".split() + SPAN
LOCUS = ("locus basis source people size families distinct_families sites "
         "dated gap_years references length_cm").split() + SPAN
PERSON = "person family site assay intervals kind earliest latest year_count age_count source".split()


def digest(rows):
    return sha256(encode(sorted(map(encode, rows))).encode()).hexdigest()


def locus_id(panel, basis, source, people, span):
    """Stable identifier for one group on a single map and release."""
    identity = [panel.digest, basis, source, sorted(people), span.values()]
    return sha256(encode(identity).encode()).hexdigest()


def _families(layer, blocks):
    """A documented connection always unites two blocks, including through an isolate."""
    parent = {x: x for x in layer.people}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def join(a, b):
        left, right = sorted((find(a), find(b)))
        parent[right] = left

    for (a, b), r in layer.evidence.items():
        if r["evidence"] in ("parent_child", "recorded"):
            join(a, b)
    seen, first = set(), {}
    for r in blocks:
        require(set(r) == {"release", "person", "family"} and r["release"] == layer.panel.digest,
                "Expected release-bound family blocks")
        x, name = r["person"], label(r["family"])
        require(x in parent and x not in seen, "Unknown, reserved or duplicate block member")
        seen.add(x)
        join(x, first.setdefault(name, x))
    require(not blocks or seen == layer.people, "Supply one block per nonreserved person")
    return {x: find(x) for x in parent}


def _intervals(layer, screens):
    for (a, b), links in layer.links.items():
        for link in links:
            source = layer.panel.link_sources.get(link)
            yield "measured", None if source is None else label(source), a, b, link.span, link.ref
    seen = set()
    for r in screens:
        require(set(r) == {"release", "build", "source", "a", "b", "span", "ref"}
                and r["release"] == layer.panel.digest and r["build"] == layer.panel.build,
                "Expected a screen on this release and build")
        a, b = layer.check(r["a"], r["b"])
        source, ref, span = label(r["source"]), label(r["ref"]), Span.parse(r["span"])
        key = source, a, b, span
        require(key not in seen, "Duplicate screen interval")
        seen.add(key)
        if not layer.held((a, b)) and (a, b) not in layer.hidden:
            yield "screen", source, a, b, span, ref


def _groups(edges, minimum, max_size):
    """Extend a sorted clique only while every edge has a common physical and genetic span."""
    after = defaultdict(set)
    for a, b in edges:
        after[a].add(b)

    def extend(people, possible, states):
        for x in sorted(possible):
            current = states
            for a in people:
                new = {}
                for span, refs in current.items():
                    for candidate, ref in edges[a, x]:
                        hit = candidate if span is None else span.intersect(candidate, minimum)
                        if hit is not None:
                            # One stable witness per identical intersection. All inputs remain indexed.
                            witness = refs + (ref,)
                            if hit not in new or witness < new[hit]:
                                new[hit] = witness
                current = new
                if not current:
                    break
            if current:
                group = people + (x,)
                for hit, refs in current.items():
                    yield group, hit, refs
                if len(group) < max_size:
                    yield from extend(group, possible & after[x], current)

    for a in sorted(after):
        yield from extend((a,), after[a], {None: ()})


def report(panel, *, records=(), dates=(), state=None, hide=(), blocks=(), screens=(),
           region=None, max_size=4, independent=False, junctions=None):
    """Return exportable review tables. A region selects by overlap without clipping the evidence."""
    require(type(max_size) is int and 2 <= max_size <= 4, "Choose a maximum size of 2, 3 or 4")
    if region is not None:
        require(len(region) == 3 and all(type(i) is int and i > 0 for i in region)
                and region[1] <= region[2], "Expected chromosome and inclusive base-pair bounds")
    records, dates, screens, blocks = map(list, (records, dates, screens, blocks))
    layer = Layer(panel, records, state, hide)
    times, notes = calendar({x: panel.people[x] for x in layer.people}, layer.births, dates, panel.digest)
    families = _families(layer, blocks)

    def overlaps(span):
        return region is None or (span.chrom == region[0] and span.start_bp <= region[2]
                                  and region[1] <= span.end_bp)

    def site(person):
        return panel.people[person].get("site") or NA

    counts = defaultdict(int)
    windows = defaultdict(lambda: defaultdict(list))
    intervals, groups = [], []
    evidence = _intervals(layer, screens)
    if junctions is not None:
        evidence = list(evidence)
    for basis, source, a, b, span, ref in evidence:
        if not overlaps(span):
            continue
        counts[a] += 1
        counts[b] += 1
        relationship = layer.evidence.get((a, b), {}).get("evidence", NA)
        intervals.append(dict(basis=basis, source=source, a=a, b=b, ref=ref,
                              relationship=relationship, **coords(span)))
        if span.length >= panel.minimum and (not independent or families[a] != families[b]):
            windows[basis, source, span.chrom][a, b].append((span, ref))

    for (basis, source, _), edges in windows.items():
        for ids, span, refs in _groups(edges, panel.minimum, max_size):
            if not overlaps(span):
                continue
            blocks_here = [families[x] for x in ids]
            known = [times[x] for x in ids if times[x] is not None]
            gap = NA
            if len(known) == len(ids):
                gap = max(0, max(t.first for t in known) - min(t.last for t in known))
            # References follow AB, AC, BC, AD, BD, CD. Include both endpoint IDs explicitly.
            arms = [(a, b) for b in ids for a in ids if a < b]
            references = [[a, b, r] for (a, b), r in zip(arms, refs, strict=True)]
            groups.append(dict(locus=locus_id(panel, basis, source, ids, span),
                               basis=basis, source=source, people=encode(ids), size=len(ids),
                               families=encode(blocks_here), distinct_families=len(set(blocks_here)),
                               sites=encode([site(x) for x in ids]), dated=len(known), gap_years=gap,
                               references=encode(references), length_cm=str(span.length), **coords(span)))

    def position(row):
        return row["chrom"], row["start_bp"], row["end_bp"], row["basis"], row["source"] or ""

    groups.sort(key=lambda r: (*position(r), -r["size"], r["people"], r["locus"]))
    intervals.sort(key=lambda r: (*position(r), r["a"], r["b"], r["start_cm"], r["end_cm"], r["ref"]))
    members = []
    for r in inventory(times, notes):
        x = r["person"]
        members.append(dict(**r, family=families[x], site=site(x),
                            assay=panel.people[x]["assay"], intervals=counts[x]))
    summary = dict(release=panel.digest, build=panel.build, min_cm=str(panel.minimum),
                   evidence_sha256=digest(records), dates_sha256=digest(dates),
                   screens_sha256=digest(screens), blocks_sha256=digest(blocks),
                   intervals_sha256=digest(intervals), hidden=encode(sorted(layer.hidden)),
                   region=encode(region), max_size=max_size, independent=int(independent),
                   people=len(members), families=len(set(families.values())),
                   measured=sum(r["basis"] == "measured" for r in intervals),
                   screened=sum(r["basis"] == "screen" for r in intervals),
                   **{name: sum(r["size"] == n for r in groups)
                      for n, name in enumerate(("pairs", "triples", "quartets"), 2)})
    tables = {"summary": ([summary], None), "intervals": (intervals, INTERVAL),
              "people": (members, PERSON), "loci": (groups, LOCUS)}
    if junctions is not None:
        from .junctions import report as changes
        maximum = number(junctions)
        extra = changes(layer, evidence, families, times, independent, region, maximum)
        summary.update(max_gap_cm=str(maximum), **{name: len(rows) for name, (rows, _) in extra.items()})
        tables.update(extra)
    return tables


def _read(path):
    if not path:
        return []
    records = [decode(line) for line in path.read_text(encoding="utf-8").splitlines()]
    require(all(isinstance(row, dict) for row in records), "Expected one object per line")
    return records


def main(argv=None):
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--version", action="version", version=f"genetic-network-discovery {__version__}")
    cli.add_argument("panel", type=Path)
    cli.add_argument("--region", nargs=3, type=int, metavar=("CHROM", "FIRST_BP", "LAST_BP"))
    cli.add_argument("--max-size", type=int, choices=(2, 3, 4), default=4)
    cli.add_argument("--junctions", metavar="MAX_GAP_CM",
                     help="Also compare changing partners with overlaps or gaps up to this many cM")
    cli.add_argument("--independent", action="store_true", help="One person per family block in each group")
    cli.add_argument("--evidence", type=Path, help="Panel-bound pedigree evidence and identity holds")
    cli.add_argument("--dates", type=Path, help="Reviewed calendar overrides in TSV")
    cli.add_argument("--hide", nargs=2, action="append", default=[], metavar=("A", "B"))
    cli.add_argument("--state", type=Path, help="Existing register, read only")
    cli.add_argument("--screens", type=Path, help="Separate candidate intervals in JSON Lines")
    cli.add_argument("--blocks", type=Path, help="Additional family blocks in JSON Lines")
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args(argv)
    try:
        blocks = _read(args.blocks)
        require(args.blocks is None or blocks, "Empty family file")
        tables = report(Panel.read(args.panel), records=_read(args.evidence), dates=read_dates(args.dates),
                        state=args.state, hide=args.hide, blocks=blocks, screens=_read(args.screens),
                        region=args.region, max_size=args.max_size, independent=args.independent,
                        junctions=args.junctions)
        export(tables, args.out)
        print(encode(tables["summary"][0][0]))
    except (ValueError, TypeError, KeyError, OSError, sqlite3.Error) as exc:
        cli.error(str(exc))


if __name__ == "__main__":
    main()

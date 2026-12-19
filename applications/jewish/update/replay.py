"""Compare the same 28 historical origins and 1,916 registered participants across releases."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

from genetic_network.engine import routes
from genetic_network.model import require
from genetic_network.placement import INTERVAL, placements
from genetic_network.workflow import PATH, TASK, coords, run, save

from .build import build
from .evidence import pair
from .handoff import rehearse

LIVE = ("original", "main", "exploratory")


def reached(panel, root=None):
    return {r.last for r in routes(panel, {}, root=root)}


def names(ids):
    return ",".join(sorted(ids)) or "none"


def intersections(panel):
    """How many surviving modern intervals could enter each exploratory cross-era segment?"""
    evidence = []
    starts = list(routes(panel, {}, all_entries=True))
    for link in panel.links:
        if not link.ref.startswith("10/") or not {link.a,link.b} & panel.roots:
            continue
        origin, target = sorted((link.a,link.b), key=panel.years.get, reverse=True)
        paths = [r for r in starts if r.last == origin and target not in r.people]
        same = [r for r in paths if r.span.chrom == link.span.chrom]
        matches = [r for r in same if r.span.intersect(link.span, panel.minimum) is not None]
        evidence.append(dict(ref=link.ref, origin=origin, destination=target, **coords(link.span),
                             arriving=len(paths), same_chrom=len(same), passing=len(matches),
                             same_chrom_ranges_cm=",".join(sorted({f"{r.span.start_cm}-{r.span.end_cm}"
                                                                  for r in same})) or "none",
                             seeds=names({r.entry.seed for r in matches})))
    return evidence


def compare(panels, dest):
    old = panels["original"]
    before = reached(old)
    per_person = {p:dict(participant=p) for p in sorted(old.modern)}
    comparison, roots, pathways, intervals, examples = [], [], [], [], []
    original_intervals = set()
    for name, panel in panels.items():
        result = run(panel)
        expansion = result["summary"][0][0]
        placement = placements(panel)
        summary = placement["summary"][0][0]
        now = reached(panel)
        require(before <= now and len(now) == expansion["historical_people"], "Expansion")
        ids = {tuple(row[k] for k in INTERVAL) for row in placement["intervals"][0]}
        require(original_intervals <= ids and len(ids) == summary["intervals"], "Placement")
        if name == "original":
            original_intervals = ids
        comparison.append(dict(scenario=name, release=panel.digest, historical=len(panel.people),
                               reserved=len(panel.reserved), segments=len(panel.links),
                               linked_pairs=len({pair(l.a,l.b) for l in panel.links}),
                               origins=len(panel.roots), reached=len(now), new_people=names(now-before),
                               windows=len(panel.candidates), eligible=expansion["eligible"],
                               **{k:summary[k] for k in ("registered","with_entry","with_extension",
                                                         "modern_pairs","intervals")}))
        for root in sorted(panel.roots):
            prior, after = reached(old, root), reached(panel, root)
            require(prior <= after, root)
            roots.append(dict(scenario=name, root=root, reachable=len(after),
                              added=names(after-prior), people=names(after)))
        if name not in LIVE:
            continue
        pathways.extend(dict(scenario=name, **r) for r in result["routes"][0])
        intervals.extend(dict(scenario=name, new=int(tuple(r[k] for k in INTERVAL) not in original_intervals),
                              **r) for r in placement["intervals"][0])
        for participant in placement["participants"][0]:
            who = participant["participant"]
            tables = run(panel, person=who)
            directed = tables["summary"][0][0]
            row = per_person[who]
            require(directed["origins"] == row.setdefault("entries", participant["entries"]) and
                    directed["routes"] == row["entries"]+participant["intervals"], "Directed replay "+who)
            for field in ("intervals","eligible","batch"):
                row[name+"_"+field] = participant["intervals"] if field=="intervals" else directed[field]
            if who == "B0010":
                examples.extend(dict(scenario=name, **q) for q in tables["queue"][0])
        comparison[-1].update(with_lead=sum(r[name+"_eligible"] > 0 for r in per_person.values()))
    for row in comparison:
        row.setdefault("with_lead", "untested")
    save(dest/"comparison.tsv", comparison)
    save(dest/"reach.tsv", roots)
    save(dest/"routes.tsv", pathways, ["scenario",*PATH])
    save(dest/"participants.tsv", list(per_person.values()))
    save(dest/"intervals.tsv", intervals, ["scenario","new",*INTERVAL])
    save(dest/"intersections.tsv", intersections(panels["exploratory"]))
    save(dest/"example.tsv", examples, ["scenario",*TASK])


def report(dest):
    dest.mkdir(parents=True, exist_ok=False)
    panels = build(dest)
    with TemporaryDirectory() as tmp:
        rehearse(panels["original"], panels["main"], dest, Path(tmp))
    compare(panels, dest)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="new directory for the full comparison")
    report(parser.parse_args().out)

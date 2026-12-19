"""Replay withheld pair surveys on fresh registers without touching active requests."""
import argparse
from collections import Counter
import csv
from itertools import pairwise
from pathlib import Path
from tempfile import TemporaryDirectory

from applications.jewish.automation.coverage import coverage
from applications.jewish.automation.prepare import OUT, STARTS
from applications.jewish.replay import OUT as PRIMARY
from genetic_network.automation import advance
from genetic_network.journal import transaction
from genetic_network.model import Panel, decode, require
from genetic_network.observations import filename, identity, pair_key
from genetic_network.workflow import run, save


def materialize(folder):
    """Stage one file per pair outside the search. Do not pass the answer list to the search."""
    panel = Panel.read(OUT/"panel.jsonl")
    pairs = {pair_key(p):p for p in panel.candidates.values()}
    folder.mkdir(parents=True)
    with (OUT/"observations.jsonl").open(encoding="utf-8") as stream:
        for line in stream:
            data = decode(line)
            p = pairs.pop((data["a"], data["b"]))
            require(all(data[k] == v for k,v in identity(panel,p).items()), "Unbound fixture")
            (folder/filename(panel,p)).write_bytes(line.encode("utf-8"))
    require(not pairs, "Incomplete replay")
    return panel


def reachable(panel, start):
    """Independent closure of the existing date-ordered links."""
    visited = {start}
    frontier = [start]
    while frontier:
        here = frontier.pop()
        for edge in panel.links:
            if here in (edge.a,edge.b):
                other = edge.b if here == edge.a else edge.a
                if panel.years[other] <= panel.years[here] and other not in visited:
                    frontier.append(other)
                    visited.add(other)
    return visited


def check_order(attempts, one):
    prior = {}
    for r in attempts:
        path = r["path"].split(">")
        require((not one or path[0] == "ROQ4") and path[-1] == r["origin"], "Unreachable origin")
        for a,b in pairwise(path):
            require(prior[tuple(sorted((a,b)))] < r["round"], "Unreviewed route")
        if r["outcome"] == "pass":
            prior[tuple(sorted((r["origin"],r["target"])))] = r["round"]


def links(routes):
    return {(r["seed"],r["path"],r["chrom"],r["start_bp"],r["end_bp"],r["start_cm"],r["end_cm"])
            for r in routes if r["links"]}


def intervals(edges):
    return {(*sorted((e.a,e.b)),e.span) for e in edges}


def exercise(tmp, folder):
    panel = materialize(tmp/"files")
    original = Panel.read(PRIMARY/"panel.jsonl")
    require(not panel.links and len(panel.people) == 26 and len(panel.candidates) == 325, "Hidden panel")
    summary, rounds, comparisons = [], [], []
    searches = {}
    for key in ("all","ROQ4",*STARTS):
        state = tmp/(key+".sqlite")
        limit = 16 if key == "all" else 6
        report = advance(panel, observations=tmp/"files", state=state, rounds=80, limit=limit,
                         root=key if key == "ROQ4" else None, person=key if key in STARTS else None)
        searches[key] = report
        record, = report["summary"][0]
        attempts = report["attempts"][0]
        require(record["stop"] == "exhausted" and record["open_requests"] == 0, key)
        require(len({r["file"] for r in attempts}) == len(attempts) == record["completed"], "Double issue")
        check_order(attempts, key == "ROQ4")
        with transaction(state, panel) as journal:
            _, decisions = journal.load()
        measured = sum(len(d.evidence["tracts"]) for d in decisions.values())
        edges = [e for d in decisions.values() for e in d.links]
        counts = Counter(d.result for d in decisions.values())
        paths = report["routes"][0]
        if key == "all":
            require(len(attempts) == 325 and measured == 320 and counts["pass"] == 69
                    and len(edges) == 122 and intervals(edges) == intervals(original.links),
                    "Historical intervals differ")
        if key == "ROQ4":
            require({r["path"].split(">")[-1] for r in paths} == reachable(original,key)
                    and max(r["links"] for r in paths) > 1, "Reachability differs")
            save(folder/"routes.tsv", *report["routes"])
        summary.append(dict(start=key, limit=limit, rounds=record["rounds"], pairs=len(attempts),
                            later_origins=sum(">" in r["path"] for r in attempts),
                            **{k:counts[k] for k in ("pass","fail","sparse","no_tract")},
                            segments=measured, supported=len(edges), people=record["historical_people"],
                            longest_route=max(r["links"] for r in paths), extensions=len(links(paths))))
        rounds.extend(dict(start=key, **r) for r in report["rounds"][0])
        for r in attempts:
            comparisons.append(dict(start=key, **{k:r[k] for k in
                ("round","request","path","target","chrom","outcome","sha256")}))
    save(folder/"results.tsv", summary)
    save(folder/"rounds.tsv", rounds)
    save(folder/"comparisons.tsv", comparisons)

    # Diagnostic only. Use copies so neither participant can change the other's register.
    proposals = {pair_key(p):p for p in panel.candidates.values()}
    rows = []
    for person in STARTS:
        reference = links(run(original, person=person)["routes"][0])
        cold = links(searches[person]["routes"][0])
        known = {}
        for key in ("ROQ4","all"):
            copy = tmp/f"{person}-{key}.sqlite"
            copy.write_bytes((tmp/(key+".sqlite")).read_bytes())
            follow = run(panel, person=person, state=copy)
            known[key] = links(follow["routes"][0])
            require(known[key] <= reference, "Unexpected supported route")
        require(known["all"] == reference and cold <= reference, "Placement after expansion")
        for finding in sorted(reference):
            seed,path,chrom,_,_,lo,hi = finding
            p = proposals[tuple(sorted(path.split(">")))]
            rows.append(dict(participant=person, seed=seed, path=path, nominated_chrom=p.span.chrom,
                             nominated_start_cm=str(p.span.start_cm), nominated_end_cm=str(p.span.end_cm),
                             shared_chrom=chrom, start_cm=lo, end_cm=hi, placement_only=int(finding in cold),
                             after_ROQ4=int(finding in known["ROQ4"]), after_all=int(finding in known["all"])))
    save(folder/"placement.tsv", rows)
    coverage(tmp, folder, panel, original, searches["ROQ4"]["attempts"][0])

    empty = tmp/"empty"
    empty.mkdir()
    first = advance(original, observations=empty, state=tmp/"isolated.sqlite", rounds=10)
    with (PRIMARY/"batch.tsv").open(encoding="utf-8") as stream:
        ids = [r["request"] for r in csv.DictReader(stream, delimiter="\t")]
    record, = first["summary"][0]
    require(record["rounds"] == 1 and record["stop"] == "waiting" and record["completed"] == 0
            and record["open_requests"] == len(ids) == 6 and [r["request"] for r in first["queue"][0]] == ids,
            "Pending public requests")
    for name in ("pairs","samples"):
        save(folder/f"pending_{name}.tsv", *first[name])


def report(folder):
    folder.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as tmp:
        exercise(Path(tmp),folder)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--materialize", type=Path, help="write one observation file for each archived pair")
    mode.add_argument("--out", type=Path, help="write all replay checks using temporary registers")
    args = parser.parse_args()
    if args.materialize:
        materialize(args.materialize)
    else:
        require(not args.out.exists(), "Choose a new directory")
        report(args.out)

"""Carry over the six open requests without importing observations or touching the first register."""
import argparse
from pathlib import Path

from genetic_network.automation import advance
from genetic_network.journal import snapshot, transaction
from genetic_network.model import Panel, require
from genetic_network.workflow import SPAN, TASK, run, save

from .build import original
from .evidence import OLD, OUT, read


def match(old, new):
    previous = read(OLD/"batch.tsv")
    prior = run(old)["queue"][0]
    upcoming = run(new)["queue"][0]
    require(len(prior) == len(upcoming) == len(previous) == 6, "Batch size")
    crosswalk = []
    for record, a, b in zip(previous, prior, upcoming, strict=True):
        require(record["status"] == "issued" and
                all(str(a[k]) == record[k] for k in TASK if k != "status"), "Unexpected old request")
        require(all(a[k] == b[k] for k in TASK if k != "request") and
                a["request"] != b["request"], "Outstanding measurement changed")
        require(old.candidates[a["request"]].seeds == new.candidates[b["request"]].seeds,
                "Starting evidence changed")
        crosswalk.append(dict(previous=a["request"], current=b["request"], status="pending",
                              **{k:b[k] for k in ["origin","target","origin_assay","target_assay",
                                                    "build","protocol","source",*SPAN]}))
    return crosswalk, upcoming


def carry(old, new, source, destination):
    mapping, tasks = match(old, new)
    require(Path(source).resolve() != Path(destination).resolve(), "Keep the original register")
    before = ([x["previous"] for x in mapping], {})
    after = ([x["current"] for x in mapping], {})
    require(snapshot(source, old) == before, "Source register has changed, review it first")
    with transaction(destination, new) as journal:
        state = journal.load()
        if state == ([], {}):
            for row in tasks:
                journal.issue(row["request"], dict(row, status="issued"))
        require(journal.load() == after, "Destination register has advanced")
    require(snapshot(source, old) == before and snapshot(destination, new) == after, "Register mismatch")
    return mapping


def rehearse(old, new, dest, scratch):
    source, target = scratch/"prior.sqlite", scratch/"current.sqlite"
    run(old, state=source)
    mapping = carry(old, new, source, target)
    require(carry(old, new, source, target) == mapping, "Repeated handoff")
    save(dest/"handoff.tsv", mapping)
    folder = scratch/"empty"
    folder.mkdir()
    report = advance(new, state=target, observations=folder, rounds=10)
    require(report["summary"][0][0]["stop"] == "waiting" and
            snapshot(target, new) == ([x["current"] for x in mapping], {}), "Unanswered work")
    for name, file in (("queue","batch"),("pairs","pairs"),("samples","samples")):
        rows, fields = report[name]
        save(dest/(file+".tsv"), rows, fields)
    preview = run(new, limit=12)["queue"][0]
    require([x["request"] for x in preview[:6]] == [x["current"] for x in mapping], "Queue order")
    save(dest/"preview.tsv", preview[6:], TASK)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("previous", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    prior, _ = original()
    current = Panel.read(OUT/"panel.jsonl")
    require([{k:str(v) for k,v in x.items()} for x in match(prior,current)[0]] == read(OUT/"handoff.tsv"),
            "Unexpected release crosswalk")
    records = carry(prior, current, args.previous, args.destination)
    print(f"{len(records)} existing requests pending, no measurements dispatched.")

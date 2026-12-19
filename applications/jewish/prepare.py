"""Import compact public tables directly from one historical Git tree."""
import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from io import StringIO
from pathlib import Path
import subprocess

from genetic_network.workflow import save
from genetic_network.model import Panel, encode, require
from genetic_network.review import FIELDS, PROTOCOL, tract

REV = "7b2d8fdefc895ccc09aac6f6f9a7516c3bbcadfd"
HERE = Path(__file__).resolve().parent
HISTORY = "PRJEB107193, PRJEB53475, PRJEB106907, PRJEB55223, AADR v66.p1 doi:10.7910/DVN/FFIDCW"
MODERN = "Behar khazar3, GSE23636, " + HISTORY
GROUPS = {"04_backward": MODERN, "06_replay": HISTORY, "07_incremental": HISTORY, "08_single_seed": MODERN}
BUILD = "GRCh37"
SAMPLE = (("ROQ4", "I13862.AG"), ("I13862.AG", "I14738.SG"))


def dump(dest, rows):
    dest.write_text("".join(encode(r)+"\n" for r in rows), encoding="utf-8")


def interval(r):
    return [int(r["chrom"]), int(r["start_bp"]), int(r["end_bp"]), r["start_cm"], r["end_cm"]]


def prepare(repo, folder):
    inputs, records = [], []
    def take(group, name):
        source = f"modern_placement/{group}/outputs/{name}.tsv"
        data = subprocess.check_output(["git", "-C", str(repo), "show", f"{REV}:{source}"])
        inputs.append(dict(repository="jewish-genetics", revision=REV, file=source,
                           accession=GROUPS[group], size_bytes=len(data), sha256=sha256(data).hexdigest()))
        return list(csv.DictReader(StringIO(data.decode("utf-8")), delimiter="\t"))

    quality = {r["id"]: r for r in take("04_backward", "quality") if r["exclude"] == "none"}
    require(len(quality) == 5137, "Quality register")
    people = take("06_replay", "people")
    reserved = {r[k] for r in people if r["panel"] == "older" for k in ("person", "direct")}
    med = {r["person"]: r["direct"] for r in people if r["panel"] == "medieval"}
    additions = take("07_incremental", "additions")
    roots = set(med.values()) | {r["direct"] for r in additions}
    require(len(med) == 26 and len(roots) == 28, "Historical roots")
    for r in [r for r in people if r["panel"] == "medieval"] + additions:
        q = quality[r["direct"]]
        require((q["mean_ce"], q["full_date"], q["assay"], q["build"]) ==
                (r["mean_ce"], r["date"], r["direct_assay"], BUILD), "Assay or date mismatch")

    # Both votes concern exactly the same published segment. Nomination coordinates
    # from the modern screen play no role in accepting these edges.
    counts, supported, replay = Counter(), set(), defaultdict(list)
    check = take("06_replay", "check")
    audit = take("06_replay", "audit")
    measurement_hash = sha256(encode(inputs[-2:]).encode()).hexdigest()
    for x, y in zip(check, audit, strict=True):
        a, b = med[x["a"]], med[x["b"]]
        require(all(x[k] == y[k] for k in ("a","b","source_row")) and interval(x) == interval(y),
                "Unpaired observations")
        raw = dict(segment=x["source_row"], span=interval(x),
                   check={k:x[k] for k in FIELDS}, audit={k:y[k] for k in FIELDS})
        span, first, second = tract(raw, BUILD)
        require((first, second) == (x["result"], y["result"]), "Different archived judgment")
        counts["segments"] += 1
        if first == second == "pass":
            records.append(dict(kind="link", a=a, b=b, span=span.values(), ref="06/"+x["source_row"]))
            counts["supported_segments"] += 1
            supported.add(tuple(sorted((a,b))))
        for origin, target in SAMPLE:
            if {a,b} == {origin,target}:
                replay[origin,target].append(raw)
    require(len(supported)==69 and counts["segments"]==320, "Archived support")
    counts["supported_pairs"] = len(supported)
    modern = take("08_single_seed", "participants")
    require(len(modern)==1916, "Participant register")
    for row in modern:
        records.append(dict(kind="participant", id=row["person"]))
    entry_pairs, modern_ids = {}, {}
    for row in take("08_single_seed", "entries"):
        require(row["id"] in roots and row["priority"] == row["balanced"] == "1", "Invalid entry")
        records.append(dict(kind="entry", seed=row["seed"], a=row["a"], b=row["b"],
                            origin=row["id"], span=interval(row)))
        entry_pairs[row["seed"], row["id"]] = row["window"]
        modern_ids[row["a"], row["b"], row["window"]] = row["seed"]

    active = roots.copy()
    def propose(a, b, span, source, seeds, peers):
        active.update((a,b))
        records.append(dict(kind="proposal", origin=a, target=b, span=span, source=source,
                            seeds=sorted(seeds), peers=peers))
        counts[source] += 1

    for r in take("07_incremental", "queue"):
        require(r["build"]==BUILD and r["status"]=="pending", "Later nominations")
        propose(r["origin_calls"], r["target_calls"], interval(r), "07_incremental", [], None)
    frontier = set()
    for r in take("08_single_seed", "review"):
        starts = r["seeds"].split(",")
        require(r["review"]=="pending" and all(entry_pairs[s,r["recent"]]==r["window"] for s in starts),
                "Review without a matching start")
        propose(r["recent"], r["earlier"], interval(r), "08_single_seed", starts, int(r["usable"]))
        frontier.add(r["earlier"])
    require(counts["08_single_seed"]==287 and counts["07_incremental"]==12, "Pending inventory")

    # The earlier stratified sample already measured some older-to-older pairs.
    # Bring only the reachable nominations. Every intervening check remains required.
    coords = {r["window"]: interval(r) for r in take("04_backward", "windows")}
    frozen = take("04_backward", "seeds")
    keys = {r["seed"]: r["window"] for r in frozen}
    starts = {r["seed"]:modern_ids.get((r["a"],r["b"],r["window"]),r["seed"]) for r in frozen}
    outgoing = defaultdict(list)
    for r in take("04_backward", "paths"):
        outgoing[r["recent"]].append(r)
    by_window, visited = defaultdict(list), set()
    while frontier:
        who = min(frontier)
        frontier.remove(who)
        visited.add(who)
        for r in outgoing[who]:
            nxt = r["earlier"]
            if nxt not in visited:
                frontier.add(nxt)
            by_window[who, nxt, keys[r["seed"]]].append(r)
    for (a,b,w), group in sorted(by_window.items()):
        require(len({r["usable"] for r in group})==1, "Inconsistent peers")
        propose(a, b, coords[w], "04_backward", [starts[r["seed"]] for r in group], int(group[0]["usable"]))

    rows = [dict(kind="panel", schema=1, name="Erfurt and Tàrrega", build=BUILD, min_cm="4")]
    for who in sorted(active):
        r = quality[who]
        require(r["build"] == BUILD and r["release"].lower()=="pass", "Unreviewed input")
        rows.append(dict(kind="person", id=who, root=who in roots, reserved=who in reserved,
                         site=r["site"], mean_ce=r["mean_ce"], date=r["full_date"], assay=r["assay"],
                         review=r["review"]))
    rows.extend(records)
    panel = Panel(rows)
    folder.mkdir(parents=True, exist_ok=True)
    dump(folder/"panel.jsonl", rows)
    counts.update(historical=len(panel.people), participants=len(panel.modern), entries=len(panel.entries),
                  proposals=len(panel.candidates))
    held = []
    for p in panel.candidates.values():
        if {p.origin, p.target} & panel.reserved:
            held.append(dict(request=p.request, origin=p.origin, target=p.target, source=p.source,
                             reason="reserved_forecast"))
    counts["reserved_requests"] = len(held)
    save(folder/"held.tsv", held)
    save(folder/"inventory.tsv", [dict(release=panel.digest, **counts)])
    windows = {r["window"]: interval(r) for r in take("06_replay", "windows")}
    nominated = {(med[r["origin"]], med[r["target"]]): windows[r["window"]]
                 for r in take("06_replay", "requests")
                 if r["root"] == "ROQ4" and r["retained"] == "100" and r["model"] == "expand"}
    save(folder/"inputs.tsv", inputs)
    demo = []
    for a,b in SAMPLE:
        demo.append(dict(origin=a, target=b, nominated=nominated[a,b], protocol=PROTOCOL, build=BUILD, complete=True,
                         origin_assay=quality[a]["assay"], target_assay=quality[b]["assay"],
                         source="06_replay/check+audit@"+REV, source_sha256=measurement_hash,
                         tracts=replay[a,b]))
    dump(folder/"replay.jsonl", demo)
    return panel


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    require(not args.out.exists(), "Build into a new directory")
    print(prepare(args.study, args.out).digest)

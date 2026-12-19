"""Normalize a complete historical inventory separately from the screening panel."""
import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from io import StringIO
from itertools import combinations
from pathlib import Path
import subprocess

from applications.jewish.prepare import BUILD, HISTORY, MODERN, REV, dump, interval
from genetic_network.model import Panel, Span, number, require
from genetic_network.observations import identity, pair_key
from genetic_network.review import FIELDS, tract
from genetic_network.workflow import save

OUT = Path(__file__).resolve().parent/"outputs"
STARTS = ("B0124", "B0417")


def screen(take):
    """Construct nominations without opening any pair outcomes."""
    people = [r for r in take("06_replay", "people") if r["panel"] == "medieval"]
    med = {r["person"]: r["direct"] for r in people}
    require(len(people) == len(med) == len(set(med.values())) == 26, "Historical register")
    rows = [dict(kind="panel", schema=1, name="Withheld medieval network", build=BUILD, min_cm="4")]
    quality = {r["id"]:r for r in take("04_backward", "quality") if r["exclude"] == "none"}
    years = {}
    for person in sorted(people, key=lambda r:r["direct"]):
        who = person["direct"]
        q = quality[who]
        require((q["mean_ce"], q["full_date"], q["assay"], q["build"], q["release"].lower()) ==
                (person["mean_ce"], person["date"], person["direct_assay"], BUILD, "pass"), who)
        years[who] = number(q["mean_ce"])
        rows.append(dict(kind="person", id=who, root=True, reserved=False, site=q["site"],
                         mean_ce=q["mean_ce"], date=q["full_date"], assay=q["assay"], review=q["review"]))
    participants = take("08_single_seed", "participants", MODERN)
    require(len(participants) == 1916, "Incomplete public register")
    for r in participants:
        rows.append(dict(kind="participant", id=r["person"]))
    for r in take("08_single_seed", "entries", MODERN):
        if r["id"] not in years:
            continue
        require(r["priority"] == r["balanced"] == "1", "Unreviewed modern entry")
        rows.append(dict(kind="entry", seed=r["seed"], a=r["a"], b=r["b"],
                         origin=r["id"], span=interval(r)))
    wins = {r["window"]:interval(r) for r in take("06_replay", "windows")}
    for r in take("06_replay", "direct"):
        if r["retained"] != "100" or not {r["origin"], r["target"]} <= med.keys():
            continue
        a,b = sorted((med[r["origin"]], med[r["target"]]), key=lambda k:(-years[k], k))
        rows.append(dict(kind="proposal", origin=a, target=b, span=wins[r["window"]],
                         source="06_replay", seeds=[], peers=None))
    panel = Panel(rows)
    require(len(panel.candidates) == 325 and {pair_key(p) for p in panel.candidates.values()}
            == set(combinations(sorted(years), 2)), "Incomplete nominations")
    return rows, panel, med


def measured(panel, med, pairs, segments, check, audit):
    """Check completeness, including certified empty results, before returning any files."""
    expected = set(combinations(sorted(med), 2))
    inventory = {}
    for r in pairs:
        key = tuple(sorted((r["iid1"], r["iid2"])))
        if key in expected:
            require(key not in inventory, "Repeated pair in inventory")
            inventory[key] = int(r["n_ibd1_ge12"])
    require(inventory.keys() == expected, "Missing pair inventory")
    votes = []
    for rows in (check, audit):
        votes.append({r["source_row"]:r for r in rows})
        require(len(votes[-1]) == len(rows), "Repeated segment vote")
    counts, by_pair = Counter(), defaultdict(list)
    for i, r in enumerate(segments, 2):
        key = tuple(sorted((r["iid1"], r["iid2"])))
        if key not in expected or r["ibd_type"] != "IBD1" or number(r["length_cm"]) < 12:
            continue
        counts[key] += 1
        span = Span.parse(interval(dict(r, chrom=r["ch"])))
        require(span.chrom <= 22, "Nonautosomal inventory")
        if any(span.chrom == c and span.start_bp <= b and span.end_bp >= a for c,a,b in
               [(6,25000000,35000000), (8,7000000,13000000)]):
            continue
        x, y = (v.pop(str(i)) for v in votes)
        for v in (x, y):
            require(tuple(sorted((v["a"],v["b"]))) == key and Span.parse(interval(v)) == span
                    and number(v["length"]) == number(r["length_cm"]), f"Segment {i}")
        raw = dict(segment=str(i), span=span.values(), check={k:x[k] for k in FIELDS},
                   audit={k:y[k] for k in FIELDS})
        require(tract(raw, BUILD)[1:] == (x["result"], y["result"]), f"Votes {i}")
        by_pair[tuple(sorted(med[k] for k in key))].append(raw)
    require(not any(votes), "Extra reserved counts")
    require(all(counts[k] == inventory[k] for k in expected), "Incomplete segment table")
    return [dict(**identity(panel,p), complete=True, source="06_replay/archived_counts@"+REV,
                 tracts=by_pair[pair_key(p)]) for p in panel.candidates.values()]


def prepare(repo, folder):
    inputs = []
    def read(path, accession, expected=None):
        raw = subprocess.check_output(["git", "-C", str(repo), "show", f"{REV}:{path}"])
        digest = sha256(raw).hexdigest()
        if expected:
            require(expected["sha256"] == digest and int(expected["size_bytes"]) == len(raw),
                    f"Source manifest mismatch for {path}")
        inputs.append(dict(repository="jewish-genetics", revision=REV, file=path, accession=accession,
                           size_bytes=len(raw), sha256=digest))
        return list(csv.DictReader(StringIO(raw.decode("utf-8")), delimiter="\t"))

    def take(group, table, accession=HISTORY):
        return read(f"modern_placement/{group}/outputs/{table}.tsv", accession)

    rows, panel, med = screen(take)
    sources = {r["key"]: r for r in take("06_replay", "inputs")}
    def archive(key):
        r = sources[key]
        return read(r["source"], r["accession"], r)

    observations = measured(panel, med, archive("pair_table"), archive("segments"),
                            take("06_replay", "check"), take("06_replay", "audit"))
    folder.mkdir(parents=True, exist_ok=True)
    save(folder/"inputs.tsv", inputs)
    dump(folder/"panel.jsonl", rows)
    dump(folder/"observations.jsonl", observations)
    return panel


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    require(not args.out.exists(), "Build into a new directory")
    print(prepare(args.study, args.out).digest)

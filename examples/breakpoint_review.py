"""Review an overlapping pair of matches and a proposed core using synthetic calls."""
import argparse
import csv
from pathlib import Path
import subprocess
import sys

import numpy as np

from genetic_network.model import Panel, encode


def read(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def run(root):
    root.mkdir(parents=True, exist_ok=False)
    ids = ["center", "left", "right", "peer"]
    rows = [dict(kind="panel", schema=1, name="example", build="synthetic", min_cm=4)]
    rows.extend(dict(kind="person", id=x, assay=x, mean_ce=1000, date="950-1050 CE",
                     root=False, reserved=False, review="example") for x in ids)
    digest = Panel(rows).digest
    panel, screen, obs = root/"panel.jsonl", root/"screen.jsonl", root/"calls.npz"
    panel.write_text("".join(encode(r)+"\n" for r in rows), encoding="utf8")
    # Both center and peer match left through 28 cM and right from 20 cM.
    arms = [(who, person, lo, hi) for who in ("center", "peer")
            for person, lo, hi in (("left", 0, 28), ("right", 20, 48))]
    arms.extend([("center", "peer", 0, 48), ("left", "right", 20, 28)])
    screens = [dict(a=a, b=b, ref=a+"-"+b, source="synthetic", release=digest, build="synthetic",
                    span=[1, 1+10000*lo, 1+10000*hi, lo, hi]) for a, b, lo, hi in arms]
    screen.write_text("".join(encode(r)+"\n" for r in screens), encoding="utf8")
    inventory = root/"inventory"
    subprocess.run([sys.executable, "-B", "-m", "genetic_network.loci", panel,
                    "--screens", screen, "--junctions", "2", "--out", inventory], check=True)
    key, = [r["junction"] for r in read(inventory/"junctions.tsv") if r["focal"] == "center"]
    locus, = [r["locus"] for r in read(inventory/"loci.tsv") if r["size"] == "4"]
    repeated, = read(inventory/"recurrences.tsv")
    if {repeated["focal_a"], repeated["focal_b"]} != {"center", "peer"}:
        raise ValueError("Unexpected repeated junction")

    rng = np.random.default_rng(3301)
    n = 24000
    cm = np.arange(n)/500
    bp = 1+np.arange(n)*20
    founder = rng.integers(2, size=n)
    calls = np.column_stack([np.where((rng.random(n) < .5) & (cm >= lo) & (cm < hi),
                                      founder, rng.integers(2, size=n))
                             for lo, hi in ((0, 48), (0, 28), (20, 48), (0, 48))])
    np.savez(obs, release=digest, people=ids, assays=ids, marker_stage="unspaced",
             chrom=np.ones(n, int), bp=bp, cm=cm, tv=rng.random(n) < .3,
             ones=np.full(n, 20), zeros=np.full(n, 20), calls=calls)
    for option, item, name in (("--junction", key, "change"), ("--locus", locus, "core")):
        subprocess.run([sys.executable, "-B", "-m", "genetic_kinship", "breakpoints", panel,
                        "--people", *ids, "--observations", obs, option, inventory, item,
                        "--out", root/name], check=True)

    first = read(root/"change/review.tsv")[0]
    if first["first_fit"] != "overlap/forward" or first["status"] != "review_only":
        raise ValueError("Expected evidence of a same-copy overlap")
    print("Initial comparison", first["first_fit"], "using", first["ts"], "transitions")
    rows = read(root/"core/carriers.tsv")
    for side, expected in (("left", "1,2,4"), ("right", "1,3,4")):
        good = [r for r in rows if r["selection"] == "full" and r["error"] == "0.0"
                and r["markers"] == "all" and r["omitted"] == "0" and r["side"] == side]
        seen = [r for r in good if int(r["observed"])]
        missing = [r for r in good if not int(r["observed"])]
        n = sum(r["favored"] == expected for r in seen)
        print(side, n, "of", len(seen), "observed bins favor columns", expected)
        if len(seen) != 40 or n < 35:
            raise ValueError("Expected different subsets on the two flanks")
        if len(missing) != (8 if side == "right" else 0) or any(
                r["status"] != "unobserved" or r["favored"] != "NA" for r in missing):
            raise ValueError("Missing bins must stay unresolved")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    run(cli.parse_args().folder)

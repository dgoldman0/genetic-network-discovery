"""Pass one synthetic screened quartet from Discovery to Genetic Kinship."""
import argparse
import csv
from itertools import combinations
from pathlib import Path
import subprocess
import sys

import numpy as np
from genetic_network.model import Panel, encode


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def run(folder):
    folder.mkdir(parents=True, exist_ok=False)
    ids = ["parent", "child", "third", "fourth"]
    rows = [dict(kind="panel", schema=1, name="synthetic", build="toy", min_cm=4)]
    rows.extend(dict(kind="person", id=x, assay=x, mean_ce=1000, date="940-1060 CE",
                     review="synthetic", root=False, reserved=False) for x in ids)
    release = Panel(rows).digest
    panel, arms, screens = (folder/(s+".jsonl") for s in ("panel","arms","screens"))
    panel.write_text("".join(encode(r)+"\n" for r in rows))
    arm = dict(kind="arm", release=release, source="toy", a=ids[0], b=ids[1], parent=ids[0],
               evidence="parent_child", markers=None, detection=None, copy="unknown")
    arms.write_text(encode(arm)+"\n")
    # The six input intervals are hypotheses supplied by the synthetic study.
    spans = [dict(release=release, build="toy", source="demo", a=a, b=b, ref=a+"/"+b,
                  span=[1,10000,80000,2,10]) for a,b in combinations(ids,2)]
    screens.write_text("".join(encode(r)+"\n" for r in spans))
    inventory = folder/"inventory"
    subprocess.run([sys.executable, "-B", "-m", "genetic_network.loci", panel,
                    "--evidence", arms, "--screens", screens, "--out", inventory], check=True)
    locus, = [r for r in read(inventory/"loci.tsv") if r["size"]=="4"]
    if locus["basis"] != "screen" or locus["distinct_families"]!="3":
        raise ValueError("Unexpected interval or family count")

    # Left of the gap everyone carries T. Right of it the two additional
    # people carry U, the parent's other copy. Each observation samples one copy.
    rng = np.random.default_rng(3102)
    n = 4096
    i = np.arange(n)
    t, u, m, v, x = rng.integers(0, 2, (5,n), dtype=np.uint8)
    shared = np.where(i < n//2, t, u)
    calls = np.column_stack([np.where(rng.integers(0,2,n), a, b)
                             for a,b in ((t,u),(t,m),(shared,v),(shared,x))])
    obs, result = folder/"calls.npz", folder/"copies"
    np.savez(obs, release=release, people=ids, assays=ids, marker_stage="unspaced",
             bp=10000 + 10*i + 20000*(i>=n//2), chrom=np.ones(n,int), cm=2+8*i/n,
             zeros=np.full(n,20), ones=np.full(n,20), calls=calls, tv=i%2==1)
    subprocess.run([sys.executable, "-B", "-m", "genetic_kinship", "copies", panel,
                    "--evidence", arms, "--people", *ids, "--parent-child", "--observations", obs,
                    "--locus", inventory, locus["locus"], "--split-bp", "40000", "--out", result], check=True)
    sides = [r for r in read(result/"flanks.tsv") if r["comparison"]=="parent_child"]
    if len(sides)!=4 or not all(float(r["difference"])*(1 if r["side"]=="left" else -1)>0
                               for r in sides):
        raise ValueError("Expected opposing copy evidence across the gap")
    for r in sides:
        print(r["markers"], r["side"], r["observed"], r["difference"])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    run(parser.parse_args().folder)

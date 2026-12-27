"""Replay the public backward screen from locked grids and historical calls."""
from __future__ import annotations

import argparse
import base64
from collections import Counter
import csv
from io import StringIO
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import zlib

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
TOOLS = ROOT / "tools/experimental"
sys.path.insert(0, str(TOOLS))
sys.path.insert(0, str(ROOT))

from genetic_network.model import require
from prescreen_global import file_sha256, write_tsv
from profile_inputs import read
from profile_scan import main as scan

REV = "7b2d8fdefc895ccc09aac6f6f9a7516c3bbcadfd"
STUDY = "modern_placement/04_backward/outputs/"
LOCKS = "modern_placement/08_single_seed/outputs/"


def table(repo, name, prefix=STUDY):
    path = prefix + name + ".tsv"
    data = subprocess.check_output(["git", "-C", repo, "show", f"{REV}:{path}"])
    return list(csv.DictReader(StringIO(data.decode("utf-8")), delimiter="\t"))


def inputs(repo, cache, matrix, root):
    """Convert only the pinned public observations. Never use saved hits as input."""
    sources = {r["key"]: r for r in table(repo, "inputs")}
    snp = cache / Path(sources["snp"]["source"]).name
    for path, name in ((matrix, "matrix"), (snp, "snp")):
        require(file_sha256(path) == sources[name]["sha256"], f"Different public input: {name}")
    locked = {r["file"]: r["sha256"] for name in ("modern_lock", "historical_lock")
              for r in table(repo, name, LOCKS)}
    for name in ("AA.npz", "AB.npz", "BB.npz", "both_arrays.npy", "map.npz"):
        require(file_sha256(cache / name) == locked[name], f"Different public input: {name}")

    bundle, ref, queries = (root / name for name in ("bundle", "reference", "queries"))
    for folder in (bundle, ref, queries):
        folder.mkdir()
    people = [r for r in table(repo, "quality") if r["exclude"] == "none"]
    roster = table(repo, "historical_roster", "medieval_jewish_kinship/outputs/")
    periods = ["-500-500", "501-850", "851-1399", "1400-1850"]
    ids = [r["id"] for r in people]
    rows = [int(r["idx"]) for r in people]
    require(len(ids) == 5137 and ids == [roster[i]["genetic_id"] for i in rows], "Roster alignment")
    panel = [dict(genetic_id=r["id"], master_id=roster[i]["master_id"],
                  period_order=periods.index(r["period"]),
                  **{k: r[k] for k in ("period", "mean_ce", "country", "site", "assay", "coverage")})
             for r, i in zip(people, rows)]
    write_tsv(bundle / "panel.tsv", panel, list(panel[0]))

    markers = bundle / "markers.snp"
    with np.load(cache / "map.npz") as m, np.load(matrix) as data:
        require(data["genetic_id"][rows].tolist() == ids and np.array_equal(data["cm"], m["cm"])
                and np.array_equal(data["is_tv"], m["tv"]), "Historical map or sample mismatch")
        chrom, bp, cm = data["chrom"].tolist(), data["bp37"].tolist(), m["cm"].tolist()
        n, j = len(bp), 0
        with snp.open() as stream, markers.open("w") as dest:
            for line in stream:
                site, c, _, x, a, b = line.split()
                if (c == str(chrom[j]) and int(x) == bp[j] and
                        a + b in ("AC", "CA", "GT", "TG", "AG", "GA", "TC", "CT")):
                    print(site, c, cm[j], x, a, b, file=dest)
                    j += 1
                    if j == n:
                        break
        require(j == n, "Incomplete allele map")
        digest = file_sha256(markers)
        np.savez(ref / "map.npz", snp_sha256=digest, q=m["q"], cm=m["cm"], tv=m["tv"],
                 array_sites=np.load(cache / "both_arrays.npy"))
        np.savez(bundle / "panel.npz", genetic_id=ids, snp_sha256=digest, packed_mat=data["packed_mat"][rows])

    windows = table(repo, "windows")
    write_tsv(ref / "windows.tsv", windows, list(windows[0]))
    starts = [dict(profile=r["a"], seed=r["seed"], window=r["window"], grid=r["grid"], partner=r["b"])
              for r in table(repo, "seeds")]
    write_tsv(queries / "starts.tsv", starts, list(starts[0]))
    names = sorted({r["profile"] for r in starts})
    profiles = [dict(profile=x, person=x, kind="observed") for x in names]
    write_tsv(queries / "profiles.tsv", profiles, list(profiles[0]))
    calls = np.full((len(names), n), 3, dtype="u1")
    a = [f"A{i:04d}" for i in range(1449)]
    b = [f"B{i:04d}" for i in range(467)]
    for tag, partners in (("AA", a), ("BB", b), ("AB", a + b)):
        with np.load(cache / (tag + ".npz")) as z:
            g, loc = z["g"], z["loc"]
            np.savez(ref / (tag + ".npz"), snp_sha256=digest, ids=partners, g=g, loc=loc, p=z["p"])
            by_id = {x: i for i, x in enumerate(partners)}
            for i, who in enumerate(names):
                if who in by_id:
                    y, prev = g[by_id[who]], calls[i, loc]
                    require(((prev == 3) | (prev == y)).all(), "Discordant grid calls")
                    calls[i, loc] = y
    np.savez(queries / "calls.npz", snp_sha256=digest, profile=names, calls=calls)


def check(repo, root):
    """Compare identities and counts at each gate, including the observed exchange."""
    people = read(root / "extend/strata.tsv", "genetic_id period")
    periods = {r["genetic_id"]: r["period"] for r in people}

    def bits(code):
        data = zlib.decompress(base64.b85decode(code))
        return np.unpackbits(np.frombuffer(data, dtype="u1"), bitorder="little")[:len(people)]

    targets = {(r["seed"], r["person"]): int(r["already"])
               for r in read(root / "scan/targets.tsv", "seed person already")}
    require(len(targets) == 147261, "Target count")
    for row in table(repo, "masks"):
        strong = bits(row["left_mask"]) & bits(row["right_mask"])
        for i in np.flatnonzero(bits(row["weaker_mask"])):
            key = row["seed"], people[i]["genetic_id"]
            require(targets.pop(key, None) == strong[i], f"Two-half mask mismatch: {key}")
    require(not targets, "Unexpected recipients")
    expected = {(r["seed"], r["id"]) for r in table(repo, "hits") if r["priority"] == r["balanced"] == "1"}
    observed = read(root / "scan/entries.tsv", "seed person kept")
    require(len(expected) == len(observed) and expected ==
            {(r["seed"], r["person"]) for r in observed if r["kept"] == "1"}, "Direct entries")

    counts = Counter()
    gates = ("sparse", "scores_failed", "halves_failed", "tract_failed", "passed")
    with (root / "extend/opportunities.tsv").open() as stream:
        for r in csv.DictReader(stream, delimiter="\t"):
            key = r["grid"], periods[r["origin"]], periods[r["target"]], r["already"]
            counts[key, gates.index(r["result"])] += 1
    require(sum(counts.values()) == 159900, "Opportunity count")
    for r in table(repo, "links"):
        key = r["grid"], r["recent"], r["earlier"], r["already"]
        for i, name in enumerate(("tested", "enough", "scores", "halves", "paths")):
            require(sum(counts[key, k] for k in range(i, 5)) == int(r[name]), f"Gate {name}: {key}")
    paths = {(r["seed"], r["recent"], r["earlier"]): r for r in table(repo, "paths")}
    fields = "already n tv z ztv ratio left_z right_z gain tv_gain peers usable as_strong tail".split()
    for r in read(root / "extend/extensions.tsv", "seed origin target"):
        key = r["seed"], r["origin"], r["target"]
        source = paths.pop(key)
        require(all(r[k] == source[k] for k in fields), f"Extension score mismatch: {key}")
    require(not paths, "Missing historical extensions")
    summary, = read(root / "extend/summary.tsv", "paths new_paths new_targets candidates")
    require([int(summary[k]) for k in ("paths", "new_paths", "new_targets", "candidates")]
            == [15127, 8790, 5046, 14443], "Extension totals")

    expected = {(r["comparison"], r["draw"]): (r["enough"], r["passed"]) for r in table(repo, "exchange")}
    results = read(root / "exchange/exchange.tsv", "group first second draw enough passed")
    require(len(results) == 400, "Expected 40 assignments for 10 comparisons")
    for r in results:
        group = {"all": "all", "grid": r["first"], "period": r["first"] + " to " + r["second"]}[r["group"]]
        key = group, r["draw"]
        require(expected.pop(key) == (r["enough"], r["passed"]), f"Exchange mismatch: {key}")
    print("Matched all frozen targets, entries, 159,900 opportunities by gate, 15,127 paths, "
          "and 39 reassignments plus the observation overall, by grid and by period transition.")


def run(root, action, *args):
    print(action, flush=True)
    scan([action, "--out", str(root / action), *map(str, args)])


def replay(args):
    root = args.out
    root.mkdir(mode=0o700)
    with TemporaryDirectory(dir=root) as scratch:
        tmp = Path(scratch)
        inputs(args.source, args.cache, args.matrix, tmp)
        run(tmp, "prepare", "--build", "GRCh37", "--bundle", tmp / "bundle", "--reference", tmp / "reference")
        prepared = ["--prepared", tmp / "prepare"]
        run(root, "scan", *prepared, "--queries", tmp / "queries", "--protocol", TOOLS / "backward-snowball-v1.json")
        run(root, "extend", *prepared, "--scan", root / "scan")
        run(root, "exchange", *prepared, "--extension", root / "extend")
    check(args.source, root)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--source", type=Path, required=True)
    cli.add_argument("--cache", type=Path, required=True)
    cli.add_argument("--matrix", type=Path, required=True)
    cli.add_argument("--out", type=Path, required=True)
    replay(cli.parse_args())

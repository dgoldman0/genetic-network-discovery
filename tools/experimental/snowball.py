"""One fixed-window historical extension and its within-site reassignment test."""
from __future__ import annotations

from collections import defaultdict
import csv
from itertools import groupby
import math
from pathlib import Path

import numpy as np

from genetic_network.model import decode, encode, label, require
from adaptive_kinship import bundle
from ..prescreen_global import file_sha256, write_tsv
from ..profile_inputs import fingerprint, read, record, span, unique_ids, unpack_at, verify
from ..profile_scores import COORDS, tract

TARGET = "profile seed person already".split()
MATCH = "period country assay coverage site".split()


def check_protocol(p):
    counts = ("min_calls", "min_tv", "min_peers")
    thresholds = ("weak_z", "min_z", "min_tv_z", "min_half_z", "min_gain", "min_tv_gain")
    require(isinstance(p, dict) and set(p) == {"protocol", "chronology", *counts, *thresholds}
            and p["protocol"] == "backward-snowball-v1", "Invalid backward-snowball-v1 protocol or fields")
    require(p["chronology"] in ("band", "mean", "strict"), "Expected band, mean or strict chronology")
    for k in counts:
        require(type(p[k]) is int and p[k] > 0, f"Expected positive integer {k}")
    for k in thresholds:
        require(type(p[k]) in (float, int) and math.isfinite(p[k]) and p[k] >= 0, f"Invalid {k}")
    require(0 < p["weak_z"] <= 2.5, "weak_z must be positive and at most 2.5")
    require(p["min_tv"] <= p["min_calls"] and p["min_peers"] >= 2, "Invalid coverage or peer limits")
    return p


def read_protocol(path):
    return check_protocol(decode(path.read_text(encoding="utf-8")))


def provenance(p):
    sources = ("profile_inputs.py", "profile_scan.py", "profile_scores.py",
               "markers.py", "prescreen_global.py")
    implementation = {name: file_sha256(Path(__file__).parent.parent / name) for name in sources}
    implementation["snowball.py"] = file_sha256(Path(__file__))
    implementation["bundle.py"] = file_sha256(Path(bundle.__file__))
    return dict(protocol=p, protocol_sha256=fingerprint(p), numpy=np.__version__,
                implementation=implementation)


def upstream(folder, kind, ref):
    saved = verify(folder, kind)
    require(saved["reference"] == fingerprint(ref), "Different prepared reference")
    require("protocol" in saved, "Run scan with --protocol before extending")
    p = check_protocol(saved["protocol"])
    require(fingerprint(p) == saved["protocol_sha256"], "Changed backward protocol")
    needed = ("entries.tsv", "targets.tsv") if kind == "scan" else ("strata.tsv", "opportunities.tsv")
    require(set(needed) <= saved["files"].keys(), "Incomplete backward protocol manifest")
    return saved, p


class Cohort:
    """Match metadata by identifier. Roster order fixes the randomization order."""
    def __init__(self, folder, strata, p):
        self.p = p
        roster = read(folder / "panel.tsv", "genetic_id")
        self.ids = [r["genetic_id"] for r in roster]
        self.index = {name: i for i, name in enumerate(self.ids)}
        self.fields = ["genetic_id", *MATCH]
        time_fields = {"band": ["period_order"], "mean": ["mean_ce"], "strict": ["early_ce", "late_ce"]}
        self.fields += time_fields[p["chronology"]]
        rows = read(strata, " ".join(self.fields))
        names = unique_ids(r["genetic_id"] for r in rows)
        require(set(names) == set(self.ids), "Strata must cover the prepared roster exactly")
        by_id = {r["genetic_id"]: r for r in rows}
        self.people = [{k: by_id[name][k] for k in self.fields} for name in self.ids]
        peers, self.blocks = defaultdict(list), defaultdict(list)
        self.early, self.late = [], []
        bands = {}
        for i, r in enumerate(self.people):
            require(not roster[i].get("assay") or r["assay"] == roster[i]["assay"],
                    f"Different assay for {self.ids[i]}")
            key = tuple(label(r[k]) for k in MATCH)
            require(all(x.strip() not in ("NA", "..", "?") for x in key), "Missing matching stratum")
            peers[key[:-1]].append(i)
            self.blocks[key].append(i)
            if p["chronology"] == "strict":
                lo, hi = float(r["early_ce"]), float(r["late_ce"])
            elif p["chronology"] == "mean":
                lo = hi = float(r["mean_ce"])
            else:
                lo = hi = int(r["period_order"])
                require(bands.setdefault(r["period"], lo) == lo, "Inconsistent period order")
            require(math.isfinite(lo) and math.isfinite(hi) and lo <= hi, "Invalid chronological bounds")
            self.early.append(lo)
            self.late.append(hi)
        require(len(set(bands.values())) == len(bands), "Distinct periods require distinct order values")
        self.peer_pool = {i: pool for pool in peers.values() for i in pool}
        self.packed = np.load(folder / "packed.npy", mmap_mode="r")
        with np.load(folder / "model.npz") as z:
            self.q, self.tv = z["q"], z["tv"]
            self.outside = (self.q >= .05) & (self.q <= .95)
            self.outside[z["array_sites"]] = False
        with np.load(folder / "coordinates.npz") as z:
            self.cm = z["cm"]
        self.windows = {w["window"]: w for w in read(folder / "windows.tsv", "window left mid right")}


def scores(a, y, q, tv):
    """Condition on the intermediate's observed allele fraction. The score is directional."""
    valid = (a < 3) & (y < 3)
    d = np.where(valid, a * .5 - q, 0.)
    residual = d * (y * .5 - q)
    variance = d * d * q * (1 - q)
    total = residual.sum(-1)
    z = total / np.sqrt(np.maximum(1.e-15, variance.sum(-1)))
    ztv = (residual * tv).sum(-1) / np.sqrt(np.maximum(1.e-15, (variance * tv).sum(-1)))
    denom = (valid * (q + q - 2*q*q)).sum(-1)
    ratio = 1 - 2 * total / np.maximum(1.e-15, denom)
    return valid.sum(-1), (valid & tv).sum(-1), z, ztv, ratio


RESULTS = ("sparse", "scores_failed", "halves_failed", "tract_failed", "passed")
METRICS = "n tv z ztv ratio left_z right_z gain tv_gain".split()


class Window:
    """Reuse the same positions and tests for observed and reassigned pairs."""
    def __init__(self, cohort, name):
        self.cohort = cohort
        self.p = cohort.p
        w = cohort.windows[name]
        left, mid, right = (int(w[k]) for k in ("left", "mid", "right"))
        self.pos = pos = np.flatnonzero(cohort.outside[left:right]) + left
        self.mid = np.searchsorted(pos, mid)
        self.q, self.tv, self.cm = cohort.q[pos], cohort.tv[pos], cohort.cm[pos]

    def batches(self, origins, targets, full):
        p = self.p
        for start in range(0, len(origins), 256):
            sl = slice(start, start + 256)
            a = unpack_at(self.cohort.packed, origins[sl], self.pos)
            y = unpack_at(self.cohort.packed, targets[sl], self.pos)
            n, tv, z, ztv, ratio = scores(a, y, self.q, self.tv)
            adequate = (n >= p["min_calls"]) & (tv >= p["min_tv"])
            passed = adequate & (z >= p["min_z"]) & (ztv >= p["min_tv_z"])
            stage = adequate.astype("u1") + passed
            values = [n, tv, z, ztv, ratio]
            if full:
                extra = np.full((4, len(a)), np.nan)
                for j in np.flatnonzero(passed):
                    halves = [scores(a[j, s], y[j, s], self.q[s], self.tv[s])[2]
                              for s in (slice(None, self.mid), slice(self.mid, None))]
                    extra[:2, j] = halves
                    if min(halves) <= p["min_half_z"]:
                        continue
                    stage[j] = 3
                    ok = (a[j] < 3) & (y[j] < 3)
                    x, b, f = a[j] * .5, y[j] * .5, self.q
                    mis, baseline = x + b - 2*x*b, x + f - 2*x*f
                    gain, tv_gain = [tract(self.cm[s], mis[s], baseline[s])[0]
                                     for s in (ok, ok & self.tv)]
                    extra[2:, j] = gain, tv_gain
                    if gain > p["min_gain"] and tv_gain > p["min_tv_gain"]:
                        stage[j] = 4
                values.extend(extra)
            yield start, stage, values

    def rank(self, origin, target, z, ztv):
        # Descriptive rank among contemporary peers, separate from within-site exchange.
        pool = [i for i in self.cohort.peer_pool[origin]
                if self.cohort.late[target] < self.cohort.early[i]]
        usable = better = 0
        for _, stage, vals in self.batches(pool, [target] * len(pool), False):
            enough = stage > 0
            usable += int(enough.sum())
            better += int((enough & (vals[2] >= z - 1.e-9) & (vals[3] >= ztv - 1.e-9)).sum())
        require(0 < better <= usable, "Observed intermediate missing from peer comparison")
        tail = round(better / usable, 8) if usable >= self.p["min_peers"] else "NA"
        return [len(pool), usable, better, tail]


PATH = "profile seed grid partner window origin target already".split() + COORDS
OPPORTUNITY = PATH + METRICS + ["result"]
RANK = "peers usable as_strong tail".split()


def extend(args, ref, out):
    saved, p = upstream(args.scan, "scan", ref)
    cohort = Cohort(args.prepared, args.strata or args.prepared / "panel.tsv", p)
    write_tsv(out / "strata.tsv", cohort.people, cohort.fields)
    entries = defaultdict(list)
    for hit in read(args.scan / "entries.tsv", "profile seed mode person kept"):
        if hit["mode"] == "diploid" and hit["kept"] == "1":
            entries[hit["profile"], hit["seed"]].append(hit)
    counts = np.zeros(len(RESULTS), dtype="i8")
    candidates, new_targets = defaultdict(list), set()
    new_paths = 0
    with (args.scan / "targets.tsv").open(encoding="utf-8", newline="") as targets, \
            (out / "opportunities.tsv").open("w", encoding="utf-8", newline="") as opp, \
            (out / "extensions.tsv").open("w", encoding="utf-8", newline="") as ext:
        all_rows = csv.writer(opp, delimiter="\t", lineterminator="\n")
        passing = csv.writer(ext, delimiter="\t", lineterminator="\n")
        all_rows.writerow(OPPORTUNITY)
        passing.writerow(OPPORTUNITY + RANK)
        reader = csv.reader(targets, delimiter="\t")
        require(next(reader, None) == TARGET, "Different scan target columns")
        for key, group in groupby(reader, lambda row: tuple(row[:2])):
            if key not in entries:
                continue
            possible = {cohort.index[person]: int(already) for _, _, person, already in group}
            for hit in entries[key]:
                i = cohort.index[hit["person"]]
                require(possible.get(i) == 1, "Entry missing from the original two-half screen")
                older = [j for j in possible if cohort.late[j] < cohort.early[i]]
                if not older:
                    continue
                win = Window(cohort, hit["window"])
                prefix = [*key, hit["grid"], hit["partner"], hit["window"], hit["person"]]
                bounds = span(hit)
                for start, stages, values in win.batches([i] * len(older), older, True):
                    counts += np.bincount(stages, minlength=len(RESULTS))
                    for offset, stage in enumerate(stages):
                        j = older[start + offset]
                        who, already = cohort.ids[j], possible[j]
                        metrics = [int(values[0][offset]), int(values[1][offset])]
                        metrics.extend(round(float(x[offset]), 8) if stage and np.isfinite(x[offset])
                                       else "NA" for x in values[2:])
                        row = prefix + [who, already] + bounds.values() + metrics + [RESULTS[stage]]
                        all_rows.writerow(row)
                        if stage == 4:
                            rank = win.rank(i, j, values[2][offset], values[3][offset])
                            passing.writerow(row + rank)
                            candidates[hit["person"], who, bounds].append((*key, already))
                            if not already:
                                new_paths += 1
                                new_targets.add((*key, who))

    fields = ["origin", "target", *COORDS, "paths", "new_paths", "starts"]
    with (out / "candidates.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        for (origin, target, bounds), paths in sorted(candidates.items()):
            writer.writerow([origin, target, *bounds.values(), len(paths),
                             sum(1 - r[2] for r in paths), encode(sorted(paths))])
    totals = np.cumsum(counts[::-1])[::-1]
    summary = dict(zip("tested enough scores halves paths".split(), map(int, totals)))
    summary.update(new_paths=new_paths, new_targets=len(new_targets), candidates=len(candidates))
    write_tsv(out / "summary.tsv", [summary], list(summary))
    record(out, "extension", reference=fingerprint(ref), scan=fingerprint(saved),
           **provenance(p), **summary)


def assignments(cohort, draws, seed):
    """One permutation per draw, reused across every start, window and target."""
    rng = np.random.default_rng(seed)
    mapping = np.zeros((len(cohort.ids), draws + 1), dtype="i4")
    mapping[:, 0] = np.arange(len(cohort.ids))
    earliest = {}
    for _, pool in sorted(cohort.blocks.items()):
        if len(pool) < cohort.p["min_peers"]:
            continue
        limit = min(cohort.early[i] for i in pool)
        earliest.update(dict.fromkeys(pool, limit))
        copies = np.broadcast_to(np.asarray(pool)[:, None], (len(pool), draws))
        mapping[pool, 1:] = rng.permuted(copies, axis=0)
    return mapping, earliest


def exchange(args, ref, out):
    require(args.draws > 0 and args.seed >= 0, "Use positive draws and a nonnegative seed")
    saved, p = upstream(args.extension, "extension", ref)
    cohort = Cohort(args.prepared, args.extension / "strata.tsv", p)
    mapping, earliest = assignments(cohort, args.draws, args.seed)
    full = args.test == "full"
    threshold = 4 if full else 2
    counts = defaultdict(lambda: np.zeros((2, args.draws + 1), dtype="i8"))
    all_rows = ("all", "", "")
    counts[all_rows]  # Report the empty comparison too.
    small = incompatible = 0
    windows = defaultdict(list)
    with (args.extension / "opportunities.tsv").open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        require(reader.fieldnames == OPPORTUNITY, "Different opportunity columns")
        for row in reader:
            if row["already"] == "1":
                continue
            i, j = cohort.index[row["origin"]], cohort.index[row["target"]]
            if i not in earliest:
                small += 1
                continue
            # In mean and strict mode an otherwise matched substitute could be
            # the target itself or too early. Keep the entire block exchangeable.
            if cohort.late[j] >= earliest[i]:
                incompatible += 1
                continue
            windows[row["window"]].append((i, j, row["grid"], RESULTS.index(row["result"])))

    for name, rows in windows.items():
        win = Window(cohort, name)
        for lo in range(0, len(rows), 512):
            block = rows[lo:lo+512]
            # A pair may occur on several starts and in many permutations.
            # Score it once per block, then count each original opportunity.
            origins, targets = np.asarray([r[:2] for r in block], dtype="i8").T
            codes = mapping[origins].astype("i8") * len(cohort.ids) + targets[:, None]
            keys, inverse = np.unique(codes.ravel(), return_inverse=True)
            left, right = np.divmod(keys, len(cohort.ids))
            stages = np.concatenate([s for _, s, _ in win.batches(left, right, full)])
            results = stages[inverse].reshape(codes.shape)
            enough, passed = results > 0, results >= threshold
            for k, (i, j, grid, original) in enumerate(block):
                require(enough[k, 0] == (original > 0) and passed[k, 0] == (original >= threshold),
                        "Observed exchange disagrees with extension")
                periods = ("period", cohort.people[i]["period"], cohort.people[j]["period"])
                for key in (all_rows, ("grid", grid, ""), periods):
                    counts[key][0] += enough[k]
                    counts[key][1] += passed[k]

    report, summaries = [], []
    for (group, first, second), (denom, hits) in sorted(counts.items()):
        fields = dict(group=group, first=first, second=second)
        rates = [int(y) / int(x) if x else None for x, y in zip(denom, hits)]
        for draw, rate in enumerate(rates):
            report.append(dict(**fields, draw=draw, enough=denom[draw], passed=hits[draw],
                               rate=rate if rate is not None else "NA"))
        mean = tail = ge = "NA"
        if None not in rates:
            mean = math.fsum(rates[1:]) / args.draws
            ge = sum(r >= rates[0] for r in rates[1:])
            tail = (ge + 1) / (args.draws + 1)
        summaries.append(dict(**fields, enough=denom[0], passed=hits[0],
                              observed=rates[0] if rates[0] is not None else "NA",
                              mean=mean, ge=ge, p_upper=tail))
    write_tsv(out / "exchange.tsv", report, list(report[0]))
    write_tsv(out / "summary.tsv", summaries, list(summaries[0]))
    record(out, "exchange", reference=fingerprint(ref), extension=fingerprint(saved),
           test=args.test, draws=args.draws, seed=args.seed,
           eligible=sum(map(len, windows.values())), small_block=small, incompatible=incompatible,
           **provenance(p))

"""Stable overlap on repeat marker selections and matched-density controls."""
from collections import defaultdict
from contextlib import contextmanager
import ctypes as ct
import multiprocessing as mp
from pathlib import Path
import tempfile
import subprocess

import numpy as np

from .adaptive import apply_quality, cross_fit, profile, segment_disposition
from .location import MINIMUM, audit, coincident
from .gpu import counter
from .panels import ROOT, digest, load_panel, moments, write
from .regional import compiler, regional_fit
from .segment import compile_hmm, run_pair_hmm
from .stability_rules import ARMS, DRAWS, MAJORITY, WIDTH, encode, frequencies, outcomes
from . import PILOT_HASH

BASE_SEED = 0x41444E4100000000
PAIR = ["study", "id1", "id2"]
PAIR_FIELDS = PAIR + " trigger ratio z z_tv original joint all_n tv_n baseline".split() + [
    arm+"_"+k for arm in ARMS for k in ("passes", "votes", "window")] + ["evidence"]
RUN_FIELDS = PAIR + " arm draw all_n tv_n original joint llr_all llr_tv intervals".split()
TRACK_FIELDS = PAIR + ["arm", "chrom", "intervals"]
_CONTEXT = None


def compile_priority(folder):
    out = Path(folder)/"priority.so"
    subprocess.run(["gcc", "-std=c99", "-Wall", "-O3", "-fPIC", "-shared",
                    str(ROOT/"marker_priority.c"), "-o", str(out)], check=True)
    draw = ct.CDLL(str(out)).marker_draw
    ip = ct.POINTER(ct.c_int)
    draw.argtypes = [ct.c_int, ct.POINTER(ct.c_double), ct.c_double, ct.c_uint64,
                     ct.c_int, ip, ip, ip]
    draw.restype = ct.c_int
    return draw


def pointer(x):
    return x.ctypes.data_as(ct.POINTER(ct.c_int))


def seed(draw, mode, chrom):
    return BASE_SEED | (int(draw) << 8) | (int(mode == "tv") << 6) | int(chrom)


class Selection:
    """Keep the original inference engine and override only the index selection."""
    def __init__(self, lib, select):
        self.phmm_chr_hs = lib.phmm_chr_hs
        self.forward = lib.greedy_thin_cm
        self.select = select
        self.indices = {}
        self.controls = {}

    def begin(self, arm, draw):
        if arm not in ("forward", *ARMS):
            raise ValueError("Unknown marker selection")
        if self.controls and arm != "density":
            raise ValueError("Unconsumed marker controls")
        self.arm, self.draw = arm, draw
        self.sizes = {}

    def thin(self, mode, chrom, n, cm, gap, output):
        key = mode, chrom
        if self.arm == "forward":
            count = self.forward(n, cm, gap, output)
            self.indices[key] = np.ctypeslib.as_array(output, shape=(count,)).copy()
        elif self.arm == "priority":
            base = self.indices[key]
            control = np.empty_like(base)
            count = self.select(n, cm, gap, seed(self.draw, mode, chrom),
                                len(base), pointer(base), output, pointer(control))
            if count <= 0:
                raise ValueError(f"Invalid map or marker selection on {key}, code {count}")
            self.controls[key] = control[:count]
        else:
            control = self.controls.pop(key)
            count = len(control)
            np.ctypeslib.as_array(output, shape=(count,))[:] = control
        self.sizes[key] = count
        return count

    def counts(self):
        return {m+"_n": sum(n for (mode, _), n in self.sizes.items() if m == mode)
                for m in ("all", "tv")}


def recurrent_ticks(anchor, repeats):
    """Sum retained hundredths of a cM across draws, counting full-length overlaps."""
    total = 0
    for spans in repeats:
        for c, a, b in anchor:
            for d, x, y in spans:
                if c == d:
                    length = min(b, y)-max(a, x)
                    if length >= WIDTH:
                        total += length
    return total


def inspect(k, *, background=False):
    name, p, result, data, lib, hmm, select, hs, slices = _CONTEXT
    i, j = int(data["i"][k]), int(data["j"][k])
    if not i < j or result.reason[i, j]:
        raise ValueError("Invalid pair supplied to segment model")
    ids = dict(study=name, id1=p.rows[i]["genetic_id"], id2=p.rows[j]["genetic_id"])
    values = [v for v in profile(p, result, i, j) if v is not None]
    scales = result.adjustment[:, i, j]
    tv = int(result.overlap[1, i, j])
    sampler = Selection(lib, select)
    factor_row = k
    if "factor_pairs" in data:
        keys = data["factor_pairs"]
        factor_row = np.searchsorted(keys, k)
        if factor_row == len(keys) or keys[factor_row] != k:
            raise ValueError("Missing regional factors for selected pair")

    def markers(mode, c, start, end, indices):
        factor = data["factor"][int(mode == "tv"), factor_row, data["index"][start:end][indices]]
        return np.ascontiguousarray(hs[start:end][indices]*factor, np.float32)

    def run(arm, draw):
        sampler.begin(arm, draw)
        h, tracts = hmm(sampler, p.g[i], p.g[j], slices, p.cm, p.freq, markers, p.tv,
                        float(scales[0]), float(scales[1]), tv, thin=sampler.thin)
        call = segment_disposition(h, values, data["ratio"][1, k])
        a = audit(h, tracts, call)
        spans = []
        if a and a["joint"]:
            spans = [(c, x, y) for c, x, y in coincident(tracts) if y-x >= WIDTH]
        record = dict(original=call, joint=int(bool(spans)), **sampler.counts())
        if background and draw == 0:
            lengths = [y-x for _, x, y in coincident(tracts) if y-x >= WIDTH]
            record.update(total=sum(lengths), longest=max(lengths, default=0))
        return record, spans, h, a

    record, anchor, _, baseline = run("forward", 0)
    if background:
        # The density control diagnoses the sampler. Only priority draws vote.
        repeats = []
        if anchor:
            for draw in range(1, DRAWS+1):
                _, spans, _, _ = run("priority", draw)
                repeats.append(spans)
                sampler.controls.clear()
        tally = frequencies(anchor, repeats)[0] if anchor else dict(passes=0, votes=0)
        return dict(index=k, original=record["original"], total=record["total"],
                    longest=record["longest"], joint=record["joint"], passes=tally["passes"],
                    votes=tally["votes"], retained=recurrent_ticks(anchor, repeats),
                    intervals=encode(anchor))
    row = dict(**ids, trigger=int(data["trigger"][k]), ratio=round(float(data["ratio"][0, k]), 7),
               z=round(float(data["z"][0, k]), 6), z_tv=round(float(data["z"][1, k]), 6),
               **record, baseline=encode(anchor))
    records, profiles = [], []
    if not anchor:
        row.update({arm+"_"+f: "NA" for arm in ARMS for f in ("passes", "votes", "window")})
        row["evidence"] = "genome" if record["original"] == "segment" else record["original"]
        return row, records, profiles, baseline
    results = {arm: [] for arm in ARMS}
    for draw in range(1, DRAWS+1):
        for arm in ARMS:
            measurement, spans, h, _ = run(arm, draw)
            if arm == "priority":
                sizes = sampler.sizes
            elif sampler.sizes != sizes or sampler.controls:
                raise ValueError("Marker count control failed")
            results[arm].append(spans)
            records.append(dict(**ids, arm=arm, draw=draw, **measurement,
                                llr_all=h["llr_all"], llr_tv=h["llr_tv"], intervals=encode(spans)))
    for arm in ARMS:
        counts, tracks = frequencies(anchor, results[arm])
        row.update({arm+"_"+field: value for field, value in counts.items()})
        profiles.extend(dict(**ids, arm=arm, **track) for track in tracks)
    row["evidence"] = "stable" if row["priority_votes"] >= MAJORITY else "unstable"
    return row, records, profiles, baseline


@contextmanager
def worker_pool(name, panel, result, data, workers):
    """Share read-only arrays and the checked segment engine across workers."""
    global _CONTEXT
    if WIDTH != MINIMUM:
        raise ValueError("The frozen minimum interval has changed")
    with tempfile.TemporaryDirectory() as tmp:
        lib, hmm = compile_hmm(tmp), run_pair_hmm
        select = compile_priority(tmp)
        _CONTEXT = (name, panel, result, data, lib, hmm, select,
                    panel.hs.astype(np.float32, copy=False), panel.slices)
        try:
            with mp.get_context("fork").Pool(workers) as pool:
                yield pool
        finally:
            _CONTEXT = None


def execute(name, panel, result, data, selected, workers, reverse=False):
    if not selected:
        return []
    print(name, "baseline comparisons", len(selected), flush=True)
    with worker_pool(name, panel, result, data, workers) as pool:
        batch = pool.map(inspect, selected[::-1] if reverse else selected, chunksize=1)
    return batch[::-1] if reverse else batch


def summarize(name, tag, rows, possible, scored, flags, complete):
    direct = [r for r in rows if r["joint"]]
    screen = [r for r in direct if r["trigger"]]
    row = dict(study=name, group=tag, possible=possible, unscored=possible-scored,
               scored=scored, flags=flags)
    for label, series in (("direct", direct), ("screen", screen)):
        applicable = label == "screen" or complete
        row[label+"_joint"] = len(series) if applicable else "NA"
        for k, n in outcomes(series, label+"_").items():
            row[k] = n if applicable else "NA"
    return row


def public(args):
    """Fit the combined model from public inputs with no reference or pair list."""
    p = load_panel(args.roster, args.archive, args.snp)
    possible = len(p.rows)*(len(p.rows)-1)//2
    with counter(args.count_backend, args.gpu_memory_mib) as device:
        sums = moments(p, args.cache, counter=device)
        result = cross_fit(sums, cache=getattr(args, "fit_cache", None), panel_key=p.fingerprint())
        apply_quality(result, p.rows)
        scored = int(np.triu(result.reason == 0, 1).sum())
        if scored:
            with tempfile.TemporaryDirectory() as tmp:
                data, _ = regional_fit(p, sums, result, compiler(tmp), counter=device,
                                       batch_size=args.pair_batch_size, retain=lambda d: d["trigger"])
    # Release device buffers and context before forking segment workers.
    batch = []
    if scored:
        selected = data["factor_pairs"].tolist()
        batch = execute("panel", p, result, data, selected, args.workers, args.replay)
    rows = [r for r, _, _, _ in batch]
    flags = sum(r["original"] in ("segment", "genome") for r in rows)
    summary = summarize("panel", "all", rows, possible, scored, flags, False)
    return batch, [summary], p.sources


def export(folder, batch, summary, inputs):
    rows = [r for r, _, _, _ in batch]
    write(folder/"pairs.tsv", rows, PAIR_FIELDS)
    write(folder/"draws.tsv", (x for _, runs, _, _ in batch for x in runs), RUN_FIELDS)
    write(folder/"tracks.tsv", (x for _, _, tracks, _ in batch for x in tracks), TRACK_FIELDS)
    write(folder/"summary.tsv", summary)
    write(folder/"inputs.tsv", inputs)
    write(folder/"method.tsv", [dict(version=1, seed=hex(BASE_SEED), draws=DRAWS, majority=MAJORITY,
                                    width_cm=WIDTH/100, gap_cm=.035, pilot_sha256=PILOT_HASH,
                                    priority_sha256=digest(ROOT/"marker_priority.c"))])
    print(len(rows), "comparisons,", sum(r["joint"] for r in rows), "joint positives,",
          sum(r["evidence"] == "stable" for r in rows), "stable", flush=True)
    for r in summary:
        if r["group"] == "all":
            print(r["study"], "screened results,", r["flags"], "genome-wide flags,",
                  r["screen_joint"], "joint positives,", r[f"screen_priority_votes_{MAJORITY}"],
                  "with stable segment support", flush=True)


def run(args):
    folder = args.out
    if not args.replay and folder.exists() and any(folder.iterdir()):
        raise ValueError("Use a fresh output folder")
    batch, summary, sources = public(args)
    inputs = [dict(study="panel", **r) for r in sources]
    if not args.replay:
        return export(folder, batch, summary, inputs)
    with tempfile.TemporaryDirectory() as tmp:
        export(Path(tmp), batch, summary, inputs)
        for path in sorted(Path(tmp).glob("*.tsv")):
            if digest(folder / path.name) != digest(path):
                raise ValueError(f"Replay mismatch in {path.name}")

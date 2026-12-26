"""Read-only review of named first-degree candidates. Never assign a pedigree."""
from contextlib import ExitStack
import csv
import math
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

import numpy as np

from . import adaptive, first_degree as model, gpu, panels, regional, segment, stability

KEY = "id1 id2 analysis mode".split()
SCORES = "markers log_siblings log_parent_child delta favored strength".split()
TABLES = {
    "summary": KEY + "status roh overlaps heterozygous usable removed".split() + SCORES +
               "loco_min loco_max draws_sib draws_pc draws_tied draw_min draw_max perturbed_min perturbed_max".split(),
    "sensitivity": KEY + "setting draw scale error".split() + SCORES,
    "chromosomes": KEY + ["chrom"] + SCORES + ["omit_delta"],
    "profile": KEY + "chrom mid_cm markers roh_bin evidence p0 p1 p2 draw_min_p2 draw_max_p2".split(),
}
SETTINGS = (("primary", 1., 0.), ("low", .95, 0.), ("high", 1.05, 0.),
            ("error1", 1., .01), ("error2", 1., .02))
STRONG = math.log(10)


def requested(panel, pairs):
    lookup = {r["genetic_id"]: i for i, r in enumerate(panel.rows)}
    found = set()
    for a, b in pairs:
        if a not in lookup or b not in lookup:
            raise ValueError(f"Pair requires two primary genetic IDs: {a}, {b}")
        pair = tuple(sorted((lookup[a], lookup[b])))
        if a == b or pair in found:
            raise ValueError("Specify each distinct pair just once")
        found.add(pair)
    if not found:
        raise ValueError("Expected at least one candidate pair")
    return sorted(found)


def masks(panel, path):
    by_id = {r["genetic_id"]: [] for r in panel.rows}
    if path is None:
        return by_id
    slices = panel.slices
    with path.open(encoding="utf-8", newline="") as f:
        rows = csv.DictReader(f, delimiter="\t")
        if rows.fieldnames != ["genetic_id", "chrom", "start_cm", "end_cm"]:
            raise ValueError("Expected ROH columns genetic_id, chrom, start_cm, end_cm")
        for row in rows:
            name = row["genetic_id"]
            if name not in by_id or None in row or None in row.values():
                raise ValueError(f"Invalid ROH record at line {rows.line_num}")
            c = int(row["chrom"])
            lo, hi = float(row["start_cm"]), float(row["end_cm"])
            if not (1 <= c <= 22 and math.isfinite(lo) and math.isfinite(hi) and lo < hi):
                raise ValueError(f"Invalid ROH interval at line {rows.line_num}")
            _, start, end = slices[c-1]
            if hi <= panel.cm[start] or lo > panel.cm[end-1]:
                raise ValueError(f"ROH interval outside retained map at line {rows.line_num}")
            by_id[name].append((c, lo, hi))
    return by_id


def score(ll, n):
    pc, sib = ll
    delta = float(sib-pc)
    if round(delta, 9) == 0:
        delta = 0.
    favored = "siblings" if delta > 0 else "parent_child" if delta < 0 else "tie"
    return dict(markers=int(n), log_siblings=float(sib), log_parent_child=float(pc),
                delta=delta, favored=favored, strength="strong" if abs(delta) >= STRONG else "weak")


def report(write, fit, p, pair, grid, draws, expected, mask, in_roh, info):
    filtered = [ix[~mask[ix]] for ix in draws]
    if any(not len(ix) for ix in filtered):
        write("summary", dict(info, status="insufficient_markers"))
        return
    ix = filtered[0]
    primary = model.Map.merge(p, ix, pair, expected, grid)
    key = {field: info[field] for field in KEY}
    changes, repeated, perturbed = [], [], []
    for name, scale, error in SETTINGS:
        ll, post = primary.evaluate(fit, error=error, scale=scale)
        result = score(ll.sum(axis=0), len(ix))
        write("sensitivity", dict(key, setting=name, draw=0, scale=scale, error=error, **result))
        if name == "primary":
            base, profile, original = ll, post, result
        else:
            perturbed.append(result["delta"])
    for draw, chosen in enumerate(filtered[1:], 1):
        view = model.Map.merge(p, chosen, pair, expected, grid)
        ll, post = view.evaluate(fit)
        result = score(ll.sum(axis=0), len(chosen))
        changes.append(result["delta"])
        repeated.append(post[:, 2])
        write("sensitivity", dict(key, setting="priority", draw=draw, scale=1., error=0., **result))
    omission = original["delta"] - (base[:, 1]-base[:, 0])
    write("summary", dict(info, status="conditional", **original,
                          loco_min=float(omission.min()), loco_max=float(omission.max()),
                          draws_sib=sum(v > 0 for v in changes), draws_pc=sum(v < 0 for v in changes),
                          draws_tied=changes.count(0.), draw_min=min(changes), draw_max=max(changes),
                          perturbed_min=min(perturbed), perturbed_max=max(perturbed)))
    low, high = np.min(repeated, axis=0), np.max(repeated, axis=0)
    c, t = grid
    for chrom, line in enumerate(base, 1):
        observed = p.cm[ix[p.chrom[ix] == chrom]]
        write("chromosomes", dict(key, chrom=chrom, **score(line, len(observed)),
                                  omit_delta=float(omission[chrom-1])))
        cells = np.flatnonzero(c == chrom)
        counts = np.searchsorted(observed, t[cells]+.5)-np.searchsorted(observed, t[cells]-.5)
        for k, n in zip(cells, counts):
            evidence = "observed" if n else "interpolated" if len(observed) else "prior_only"
            write("profile", dict(key, chrom=chrom, mid_cm=float(t[k]), markers=int(n),
                                  roh_bin=int(in_roh[k]) if info["roh"] == "provided" else "NA",
                                  evidence=evidence,
                                  p0=float(profile[k, 0]), p1=float(profile[k, 1]), p2=float(profile[k, 2]),
                                  draw_min_p2=float(low[k]), draw_max_p2=float(high[k])))


def review_pair(write, p, pair, row, engines, grid, regions, supplied, background=None):
    lib, priority, fit = engines
    i, j = pair
    a, b = row["id1"], row["id2"]
    roi = regions[a]+regions[b]
    roh = "provided" if roi else "no_intervals" if supplied else "unassessed"
    shared = (p.g[i] != 3) & (p.g[j] != 3)
    eligible = shared & (p.g[i] != 1) & (p.g[j] != 1)
    excluded = model.covered(p.chrom, p.cm, roi)
    in_roh = model.covered(*grid, roi)
    status = row["status"]
    if status == "scored" and background is None:
        status = "check_identity"
    variants = {"original": np.zeros(len(shared), bool)}
    if roi:
        variants["masked"] = excluded
    for mode in ("all", "tv"):
        candidates = shared if mode == "all" else shared & p.tv
        single = candidates & eligible
        draws = None
        for analysis, mask in variants.items():
            keep = eligible & ~mask
            remaining = int((single & ~mask).sum())
            info = dict(id1=a, id2=b, analysis=analysis, mode=mode, roh=roh, overlaps=int(candidates.sum()),
                        heterozygous=int((candidates & ~single).sum()), usable=remaining,
                        removed=int(single.sum())-remaining)
            if status != "scored":
                write("summary", dict(info, status=status))
            elif keep.sum() < adaptive.MIN_OVERLAP or (keep & p.tv).sum() < adaptive.MIN_TV:
                write("summary", dict(info, status="insufficient_markers"))
            else:
                if draws is None:
                    draws = model.select(lib, priority, p, eligible, mode)
                # Use the published precision of the panel adjustments.
                scale = row["background_tv" if mode == "tv" else "background"]
                def expected(ix):
                    return background(mode, ix).astype(float)*float(scale)
                report(write, fit, p, pair, grid, draws, expected, mask, in_roh, info)


def regional_background(p, result, data, lib, k, pair):
    """Reapply the regional identity guard before any masking or thinning variants."""
    i, j = pair
    def background(mode, ix):
        factor = data["factor"][int(mode == "tv"), k, data["index"][ix]]
        return p.hs[ix].astype(np.float32)*factor

    def lookup(mode, chrom, start, end, ix):
        return background(mode, start+ix)

    stats, _ = segment.run_pair_hmm(lib, p.g[i], p.g[j], p.slices, p.cm, p.freq, lookup, p.tv,
                                   *result.adjustment[:, i, j], int(result.overlap[1, i, j]))
    ratios = [x for x in adaptive.profile(p, result, i, j) if x is not None]
    if adaptive.segment_disposition(stats, ratios, data["ratio"][1, k]) == "check_identity":
        return None
    return background


def export(folder, args):
    p = panels.load_panel(args.roster, args.archive, args.snp)
    pairs = requested(p, args.pair)
    regions = masks(p, args.roh)
    grid = model.grid(p)
    with gpu.counter(args.count_backend, args.gpu_memory_mib) as device:
        sums = panels.moments(p, args.cache, counter=device)
        result = adaptive.cross_fit(sums, cache=getattr(args, "fit_cache", None), panel_key=p.fingerprint())
        adaptive.apply_quality(result, p.rows)
        valid = [pair for pair in pairs if result.reason[pair] == 0]
        if valid:
            with TemporaryDirectory() as tmp:
                data, _ = regional.regional_fit(p, sums, result, regional.compiler(tmp), pairs=valid,
                                                batch_size=args.pair_batch_size, counter=device)
    with TemporaryDirectory() as tmp, ExitStack() as stack:
        tables = {}
        for name, fields in TABLES.items():
            file = stack.enter_context((folder/(name+".tsv")).open("w", encoding="utf-8", newline=""))
            tables[name] = csv.DictWriter(file, fields, delimiter="\t", lineterminator="\n", restval="NA")
            tables[name].writeheader()

        def write(name, row):
            tables[name].writerow({k: round(v, 9) if isinstance(v, float) else v for k, v in row.items()})

        engines = segment.compile_hmm(tmp), stability.compile_priority(tmp), model.compile_model(tmp)
        backgrounds = {}
        if valid:
            calls, _, _ = adaptive.inspect_pairs(p, result, tmp, valid)
            for k, (pair, call) in enumerate(zip(valid, calls)):
                if call["call"] != "check_identity":
                    backgrounds[pair] = regional_background(p, result, data, engines[0], k, pair)
        for pair in pairs:
            row = adaptive.pair_metrics(p, result, *pair)
            review_pair(write, p, pair, row, engines, grid, regions, args.roh is not None, backgrounds.get(pair))
    inputs = [dict(role=role, **r) for role, r in zip(("roster", "archive", "snp"), p.sources)]
    if args.roh is not None:
        inputs.append(dict(role="roh", input_id=args.roh.name, size_bytes=args.roh.stat().st_size,
                           sha256=panels.digest(args.roh)))
    panels.write(folder/"inputs.tsv", inputs)
    panels.write(folder/"method.tsv", [dict(version=1, experiment="first_degree", review_only=1,
                 local_condition="full_siblings", seed=hex(stability.BASE_SEED), draws=stability.DRAWS,
                 bin_cm=1, gap_all_cm=segment.LD_THIN_CM_ALL, gap_tv_cm=segment.LD_THIN_CM_TV,
                 strong_log_ratio=STRONG)])
    print(f"First-degree review of {len(pairs)} nominated pairs. Check summary.tsv for holds and sensitivity.")
    if args.roh is None:
        print("Runs of homozygosity unassessed. They can mimic sibling sharing.")
    print("Local probabilities assume full siblings. No relationship or segment calls were made.")


def run(args):
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        export(folder, args)
        if not args.replay:
            args.out.mkdir(parents=True, exist_ok=True)
        for path in sorted(folder.glob("*.tsv")):
            dest = args.out/path.name
            if args.replay:
                if not dest.is_file() or panels.digest(path) != panels.digest(dest):
                    raise ValueError(f"Replay mismatch in {path.name}")
            else:
                with dest.open("xb") as target, path.open("rb") as src:
                    shutil.copyfileobj(src, target)

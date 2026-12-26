#!/usr/bin/env python3
"""Learn a population background and screen packed public ancient genotypes."""
from dataclasses import dataclass
from itertools import combinations
import tempfile

import numpy as np

from .hierarchy import MIN_SUPPORT, learn, row_blocks
from .fit_cache import Fitted, cached_fit
from .consensus import consensus
from .panels import Panel, moments, write
from .segment import compile_hmm, run_pair_hmm

Z_MIN, TV_MIN, MAX_RATIO = 4.43, 2., .95
MIN_OVERLAP, MIN_TV = 3000, 600


@dataclass
class Result:
    overlap: np.ndarray
    adjustment: np.ndarray
    ratio: np.ndarray
    score: np.ndarray
    reason: np.ndarray
    predictions: np.ndarray
    members: list
    nodes: list
    iterations: list
    quality: list
    agreement: list
    branches: list
    consensus: dict
    flat_trigger: np.ndarray
    variance: np.ndarray


def agreement(trees):
    """Compare soft pair memberships without aligning arbitrary branch labels."""
    output = []
    upper = np.triu_indices(len(trees[0].membership), 1)
    for level in ("root_split", "leaf"):
        similarities = []
        for tree in trees:
            x = tree.membership
            if level == "root_split" and len(tree.paths) > 1:
                left = x[:, [p.startswith("R0") for p in tree.paths]].sum(axis=1)
                x = np.column_stack((left, 1-left))
            similarities.append((x @ x.T)[upper])
        for a, b in combinations(range(3), 2):
            x, y = similarities[a], similarities[b]
            corr = np.corrcoef(x, y)[0, 1] if min(np.ptp(x), np.ptp(y)) > 1e-10 else None
            output.append(dict(level=level, held_a=a, held_b=b,
                               mean_abs_difference=round(float(np.mean(abs(x-y))), 6),
                               correlation="NA" if corr is None else round(float(corr), 6)))
    return output


def cross_fit(sums, *, cache=None, panel_key=""):
    """Use only genotype summary matrices. Nothing in the roster enters this fit."""
    n = sums.shape[-1]
    if sums.shape != (3, 2, 3, n, n) or n < 12:
        raise ValueError("Need three folds, two marker sets and at least twelve people")
    model = cached_fit(cache, panel_key, sums, _estimate) if cache else _estimate(sums)
    # Score one row block at a time. Preserve the three-fold sum and the
    # precision of every field, including the original float64 overlaps.
    shape = (2, n, n)
    overlap, adjustment, ratio, z = (np.empty(shape) for _ in range(4))
    for sl in row_blocks(n):
        block = sums[..., sl, :]
        ov, mis, exp = block.sum(axis=0, dtype=float).transpose(1, 0, 2, 3)
        expected = np.sum(block[:, :, 2]*model.predictions[:, :, sl], axis=0)
        overlap[:, sl] = ov
        adjustment[:, sl] = expected / np.maximum(exp, 1e-10)
        ratio[:, sl] = mis / np.maximum(expected, 1e-10)
        z[:, sl] = (1-ratio[:, sl]) / np.sqrt(.70 / np.maximum(expected, 1) + model.variance[:, sl])
    return Result(overlap, adjustment, ratio, z, model.reason, model.predictions, model.members,
                  model.nodes, model.iterations, model.quality, model.agreement, model.branches,
                  model.consensus, model.flat_trigger, model.variance)


def _estimate(sums):
    n = sums.shape[-1]
    predictions = np.empty((3, 2, n, n))
    variance = np.zeros((2, n, n))
    flat_variance = np.zeros_like(variance)
    flat_expected = np.zeros_like(variance)
    weak = np.zeros(n, dtype=bool)
    unstable = np.zeros(n, dtype=bool)
    members, nodes, history, quality, trees = [], [], [], [], []
    for held in range(3):
        training, validation = (held + 1) % 3, (held + 2) % 3
        tree, trace, models, family, changing = learn(sums[training], sums[validation])
        trees.append(tree)
        unstable |= changing
        history.extend(dict(held=held, **r) for r in trace)
        nodes.extend(dict(held=held, **r) for r in tree.trace)
        for i in range(n):
            for j in np.flatnonzero(tree.membership[i] > 0):
                members.append(dict(held=held, idx=i, component=int(family[i]),
                                    path=tree.paths[j], weight=round(float(tree.membership[i, j]), 9)))
        for mode, (base, flat, dispersion, peers, flat_dispersion) in enumerate(models):
            weak |= peers < MIN_SUPPORT-1e-8
            predictions[held, mode] = base
            for sl in row_blocks(n):
                variance[mode, sl] += dispersion[sl]/3
                flat_expected[mode, sl] += flat[sl]*sums[held, mode, 2, sl]
                flat_variance[mode, sl] += flat_dispersion[sl]/3
            # Held-out losses include relatives. No label or loss feeds back into the model.
            ov, mis, exp = sums[held, mode]
            selected = np.triu(ov >= (1000 if mode == 0 else 200), 1)
            def rmse(pred):
                err = mis[selected]/exp[selected] - pred[selected]
                return round(float(np.sqrt(np.mean(err**2))), 7) if err.size else "NA"
            quality.append(dict(held=held, train=training, validate=validation,
                                markers=("all", "tv")[mode], pairs=int(selected.sum()),
                                flat_rmse=rmse(flat), adaptive_rmse=rmse(base),
                                leaves=len(tree.paths), stable=int(not changing.any())))
        # A loop's last tuple otherwise stays live through the next fit.
        del models, base, flat, dispersion, flat_dispersion, selected
    reason = np.zeros((n, n), np.uint8)
    flat_trigger = np.empty((n, n), bool)
    for sl in row_blocks(n):
        ov, mis = sums[:, :, :2, sl].sum(axis=0, dtype=float).transpose(1, 0, 2, 3)
        flat_ratio = mis / np.maximum(flat_expected[:, sl], 1e-10)
        flat_z = (1-flat_ratio) / np.sqrt(.70 / np.maximum(flat_expected[:, sl], 1) + flat_variance[:, sl])
        flat_trigger[sl] = passes(flat_z, flat_ratio)
        # Codes 1 through 4 are unresolved, never a negative relationship call.
        code = reason[sl]
        code[(np.ptp(predictions[:, 0, sl], axis=0) > .06) |
             (np.ptp(predictions[:, 1, sl], axis=0) > .10)] = 4
        code[unstable[sl, None] | unstable[None, :]] = 3
        code[weak[sl, None] | weak[None, :]] = 2
        code[(ov[0] < MIN_OVERLAP) | (ov[1] < MIN_TV)] = 1
    np.fill_diagonal(reason, 1)
    del flat_expected, flat_variance
    branches, weights = consensus(trees)
    return Fitted(predictions, variance, reason, flat_trigger, members, nodes, history, quality,
                  agreement(trees), branches, weights)


REASONS = ("scored", "low_overlap", "few_peers", "iteration_limit", "unstable_prediction", "damage")


def apply_quality(result, rows):
    # Restriction flags only affect disposition after the genotype-only inference.
    damage = np.array([r.get("damage") == "1" or "_d." in r["genetic_id"] or
                       r["genetic_id"].endswith("_d") or r["master_id"].endswith("_pmd") for r in rows])
    result.reason[(damage[:, None] | damage[None, :]) & (result.reason != 1)] = 5


def passes(score, ratio):
    return (score[0] >= Z_MIN) & (score[1] >= TV_MIN) & (ratio[0] <= MAX_RATIO)


def screen_mask(result):
    return (result.reason == 0) & passes(result.score, result.ratio)


def pair_metrics(panel, result, i, j):
    a, b = panel.rows[i], panel.rows[j]
    failures = [name for name, fail in (("all", result.score[0, i, j] < Z_MIN),
                                        ("tv", result.score[1, i, j] < TV_MIN),
                                        ("deficit", result.ratio[0, i, j] > MAX_RATIO)) if fail]
    def val(field, k):
        return round(float(field[k, i, j]), 6) if result.overlap[k, i, j] else "NA"
    return dict(id1=a["genetic_id"], id2=b["genetic_id"], overlap=int(result.overlap[0, i, j]),
                tv=int(result.overlap[1, i, j]), background=val(result.adjustment, 0),
                background_tv=val(result.adjustment, 1), adjusted=val(result.ratio, 0),
                adjusted_tv=val(result.ratio, 1), z=val(result.score, 0), z_tv=val(result.score, 1),
                status=REASONS[result.reason[i, j]],
                score_fail="NA" if result.reason[i, j] else (",".join(failures) or "none"),
                flat_trigger=int(result.reason[i, j] == 0 and result.flat_trigger[i, j]))


def segment_support(h):
    symmetric = min(h["tract_k1_alt_all"], h["tract_k1_ref_all"]) >= .15
    a, t = h["ibd_cm_all"], h["ibd_cm_tv"]
    la, lt = h["llr_all"], h["llr_tv"]
    return symmetric and (
        (a >= 80 and t >= 25 and la >= 10 and lt >= 3.5) or
        (a >= 50 and h["max_tract_all"] >= 20 and h["max_tract_tv"] >= 15 and la >= 8 and lt >= 3.5) or
        (a >= 25 and t >= 50 and la >= 5.5 and lt >= 8))


def profile(panel, result, i, j):
    a, b = panel.g[i], panel.g[j]
    values = []
    for c, lo, hi in panel.slices:
        x, y = a[lo:hi], b[lo:hi]
        xok = (x != 3) & (y != 3)
        denom = panel.hs[lo:hi][xok].sum() * result.predictions[(c-1) % 3, 0, i, j]
        x, y = x[xok] / 2., y[xok] / 2.
        values.append(round(float((x+y-2*x*y).sum()/denom), 5) if denom >= 30 else None)
    return values


def chromosome_multiplier(values):
    """Upper percentile of usable chromosome ratios on the original scale."""
    return float(np.clip(np.percentile(values, 85), .95, 1.15)) if len(values) >= 8 else 1.


def segment_disposition(h, values, ratio_tv):
    """Classify downstream evidence only. The screen controls entry to this step."""
    duplicate = (len(values) == 22 and max(abs(r-.50) for r in values) < .12) or (
        round(float(ratio_tv), 6) < .62 and h["min_chr_post1"] > .75 and h["n_chr_lo_post1"] == 0)
    if duplicate:
        return "check_identity"
    if not all(h[f"k1_{a}_gw_{m}"] > 0 for a in ("alt", "ref") for m in ("all", "tv")):
        return "asymmetric"
    return "segment" if segment_support(h) else "genome"


def segments(panel, result, work):
    selected = list(zip(*np.where(np.triu(screen_mask(result), 1))))
    print("Pairs reaching segment checks", len(selected), flush=True)
    return inspect_pairs(panel, result, work, selected)


def inspect_pairs(panel, result, work, selected):
    """Return evidence for explicit pairs. Diagnostic inspection confers no screen calls."""
    calls, profiles, tracts = [], [], []
    if not selected:
        return calls, profiles, tracts
    with tempfile.TemporaryDirectory(dir=work) as folder:
        lib = compile_hmm(folder)
        slices = panel.slices
        hs = panel.hs.astype(np.float32, copy=False)
        for i, j in selected:
            if not 0 <= i < j < len(panel.rows) or result.reason[i, j]:
                raise ValueError("Segment inspection requires a scorable unordered pair")
            metrics = pair_metrics(panel, result, i, j)
            ratios = profile(panel, result, i, j)
            values = [r for r in ratios if r is not None]
            # Use the pilot's upper-chromosome guard relative to the learned scale.
            multiplier = chromosome_multiplier(values)
            scale = result.adjustment[:, i, j] * multiplier
            h, chunks = run_pair_hmm(lib, panel.g[i], panel.g[j], slices,
                panel.cm, panel.freq, hs, panel.tv,
                float(scale[0]), float(scale[1]), metrics["tv"])
            call = segment_disposition(h, values, metrics["adjusted_tv"])
            calls.append(dict(**metrics, **h, call=call))
            ids = dict(id1=metrics["id1"], id2=metrics["id2"])
            profiles.append(dict(**ids, **{f"chr{k+1}": v if v is not None else "NA"
                                          for k, v in enumerate(ratios)}))
            if call in ("segment", "genome"):
                tracts.extend(dict(**ids, **r) for r in chunks)
    return calls, profiles, tracts


def output_headers(metrics):
    """Keep output columns stable when a new panel yields zero calls."""
    hmm = "k1_alt_gw_all k1_ref_gw_all k1_alt_gw_tv k1_ref_gw_tv".split()
    for mode in ("all", "tv"):
        hmm.extend(f"{v}_{mode}" for v in ("llr", "ibd_cm", "post_cm", "max_tract", "n_tracts",
                                          "n_tracts20", "tract_k1_alt", "tract_k1_ref"))
        if mode == "all":
            hmm.extend("min_chr_post1 max_chr_post1 n_chr_hi_post1 n_chr_lo_post1".split())
    return {"screen": [*metrics, *hmm, "call"],
            "chromosomes": ["id1", "id2", *(f"chr{c}" for c in range(1, 23))],
            "tracts": ("id1 id2 mode chrom start_cm end_cm len_cm n_snps obs_R "
                       "k1_alt k1_ref scale_bg tract_llr mean_post1").split()}


def run(panel: Panel, out, cache=None, pairs=None, *, counter=None, fit_cache=None):
    out.mkdir(exist_ok=True, parents=True)
    stats = moments(panel, cache, counter=counter)
    print("People, markers, transversions", len(panel.rows), len(panel.hs), panel.tv.sum(), flush=True)
    result = cross_fit(stats, cache=fit_cache, panel_key=panel.fingerprint())
    del stats
    apply_quality(result, panel.rows)
    print("Fitted leaves", [r["leaves"] for r in result.quality[::2]], flush=True)
    calls, profiles, tracts = segments(panel, result, out)
    write(out/"sources.tsv", panel.sources)
    write(out/"memberships.tsv", [dict(genetic_id=panel.rows[r["idx"]]["genetic_id"], **r)
                                  for r in result.members])
    write(out/"nodes.tsv", result.nodes)
    write(out/"iterations.tsv", result.iterations)
    write(out/"validation.tsv", result.quality)
    write(out/"agreement.tsv", result.agreement)
    write(out/"consensus.tsv", result.branches)
    write(out/"consensus_memberships.tsv",
          (dict(genetic_id=r["genetic_id"], path=path, weight=round(float(x[i]), 9))
           for i, r in enumerate(panel.rows) for path, x in result.consensus.items() if x[i] > 0),
          fields=("genetic_id", "path", "weight"))
    metrics = pair_metrics(panel, result, 0, 1).keys()
    headers = output_headers(metrics)
    for name, data in (("screen", calls), ("chromosomes", profiles), ("tracts", tracts)):
        write(out/f"{name}.tsv", data, fields=headers[name])
    i, j = np.triu_indices(len(panel.rows), 1)
    summary = dict(people=len(panel.rows), min_calls=panel.floor, markers=len(panel.hs),
                   transversions=int(panel.tv.sum()), pairs=len(i),
                   **{s: int((result.reason[i, j] == k).sum()) for k, s in enumerate(REASONS)},
                   triggers=len(calls), **{s: sum(c["call"] == s for c in calls)
                                          for s in ("asymmetric", "check_identity", "genome", "segment")})
    write(out/"summary.tsv", [summary])
    if pairs:
        write(pairs, (pair_metrics(panel, result, a, b) for a, b in zip(i, j)), fields=metrics)
    print(summary, flush=True)
    return result, calls

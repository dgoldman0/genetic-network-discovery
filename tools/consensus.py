"""Array operations for consensus templates, scores and continuity checks."""
from __future__ import annotations

import math

import numpy as np


def build_consensus_template(g_mem: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Infer single-copy forced alleles from diploid genotypes (k, m) in {0, 1, 2, 3}.

    Returns (allele, called_all, conflict) where:
      - allele == 0 or 2: forced single-copy allele (at least one homozygote, no opposite homozygotes)
      - allele == 1: all carriers heterozygous (unresolved)
      - allele == 3: missing in at least one carrier, or opposite-homozygote conflict among carriers
    """
    called_all = (g_mem < 3).all(axis=0)
    has_zero = (g_mem == 0).any(axis=0)
    has_two = (g_mem == 2).any(axis=0)
    conflict = called_all & has_zero & has_two
    allele = np.where(
        ~called_all | conflict,
        3,
        np.where(has_zero, 0, np.where(has_two, 2, 1)),
    ).astype(np.uint8)
    return allele, called_all, conflict


def eval_template_stats(
    raw_mat: np.ndarray,
    forced_allele: np.ndarray,
    f_match: np.ndarray,
    tv_m: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute vectorized sufficient statistics (n, s, base, var) for all SNPs and transversions."""
    called = raw_mat < 3
    called_f = called.astype(np.float64)
    n = called.sum(axis=1)
    same = np.where(raw_mat == 1, 0.5, (raw_mat == forced_allele[None, :]).astype(np.float64))
    s_all = (same * called_f).sum(axis=1)
    base_all = called_f @ f_match
    var_all = called_f @ (f_match * (1.0 - f_match))

    tv_mask = called & tv_m[None, :]
    tv_f = tv_mask.astype(np.float64)
    tv_n = tv_mask.sum(axis=1)
    s_tv = (same * tv_f).sum(axis=1)
    base_tv = tv_f @ f_match
    var_tv = tv_f @ (f_match * (1.0 - f_match))
    return n, s_all, base_all, var_all, tv_n, s_tv, base_tv, var_tv


def _scores_from_stats(
    n: np.ndarray,
    s_all: np.ndarray,
    base_all: np.ndarray,
    var_all: np.ndarray,
    tv_n: np.ndarray,
    s_tv: np.ndarray,
    base_tv: np.ndarray,
    var_tv: np.ndarray,
    *,
    min_n: int,
    min_tv: int,
    min_z: float,
    min_ztv: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    z = np.where(var_all > 1e-12, (s_all - base_all) / np.sqrt(np.maximum(1e-12, var_all)), 0.0)
    z_tv = np.where(var_tv > 1e-12, (s_tv - base_tv) / np.sqrt(np.maximum(1e-12, var_tv)), 0.0)
    enough = n >= min_n
    screen = enough & (z >= min_z)
    ztv_ok = (z_tv > 0.0) if min_ztv == 0.0 else (z_tv >= min_ztv)
    replicate = screen & (tv_n >= min_tv) & ztv_ok
    return n, z, tv_n, z_tv, enough, screen, replicate


def eval_template_scores(
    raw_mat: np.ndarray,
    forced_allele: np.ndarray,
    f_match: np.ndarray,
    tv_m: np.ndarray,
    *,
    min_n: int,
    min_tv: int,
    min_z: float,
    min_ztv: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Vectorized standardized excess-agreement scoring on forced template sites."""
    stats = eval_template_stats(raw_mat, forced_allele, f_match, tv_m)
    return _scores_from_stats(*stats, min_n=min_n, min_tv=min_tv, min_z=min_z, min_ztv=min_ztv)


def oh_audit_pair(
    carrier_gt: np.ndarray,
    target_raw: np.ndarray,
    bp_al: np.ndarray,
    tv_al: np.ndarray,
    start_bp: int,
    end_bp: int,
    *,
    pad_bp: int = 5_000_000,
    min_hom: int = 100,
    min_tv_hom: int = 20,
) -> dict:
    """Compare diploid-carrier homozygous sites vs. target homozygous calls inside vs. outside the locus."""
    hom = ((carrier_gt == 0) | (carrier_gt == 2)) & ((target_raw == 0) | (target_raw == 2))
    oh = hom & (carrier_gt != target_raw)
    in_m = (bp_al >= start_bp) & (bp_al <= end_bp)
    out_m = (bp_al < start_bp - pad_bp) | (bp_al > end_bp + pad_bp)

    in_n = int((hom & in_m).sum())
    in_oh = int((oh & in_m).sum())
    out_n = int((hom & out_m).sum())
    out_oh = int((oh & out_m).sum())

    in_tv_n = int((hom & tv_al & in_m).sum())
    in_tv_oh = int((oh & tv_al & in_m).sum())
    out_tv_n = int((hom & tv_al & out_m).sum())
    out_tv_oh = int((oh & tv_al & out_m).sum())

    in_pct = round(100.0 * in_oh / max(1, in_n), 3)
    out_pct = round(100.0 * out_oh / max(1, out_n), 3)
    in_tv_pct = round(100.0 * in_tv_oh / max(1, in_tv_n), 3)
    out_tv_pct = round(100.0 * out_tv_oh / max(1, out_tv_n), 3)
    ratio_all = round(in_pct / out_pct, 4) if out_pct > 0.0 else 9.999
    ratio_tv = round(in_tv_pct / out_tv_pct, 4) if out_tv_pct > 0.0 else 9.999

    if in_n < min_hom or in_tv_n < min_tv_hom or out_n < min_hom or out_tv_n < min_tv_hom or out_pct <= 0.0 or out_tv_pct <= 0.0:
        tier = "underpowered"
    elif ratio_all < 0.50 and ratio_tv < 0.50:
        tier = "low_oh"
    elif ratio_all < 0.65 and ratio_tv < 0.65:
        tier = "borderline_oh"
    else:
        tier = "high_oh"

    return dict(
        in_hom_n=in_n, in_oh_n=in_oh, in_oh_pct=in_pct,
        out_hom_n=out_n, out_oh_pct=out_pct, oh_ratio_all=ratio_all,
        in_tv_hom_n=in_tv_n, in_tv_oh_n=in_tv_oh, in_tv_oh_pct=in_tv_pct,
        out_tv_hom_n=out_tv_n, out_tv_oh_pct=out_tv_pct, oh_ratio_tv=ratio_tv,
        oh_tier=tier,
    )


def two_state_ibd1_hmm(
    cm: np.ndarray,
    mis: np.ndarray,
    e0: np.ndarray,
    *,
    ibd1_scale: float = 0.75,
    r_enter: float = 0.004,
    r_exit: float = 0.08,
    prior: float = 0.015,
) -> tuple[float, np.ndarray]:
    """Two-state IBD1 forward-backward HMM matching 04_backward / Stage 3D."""
    e0_c = np.clip(e0, 1e-4, 1.0 - 1e-4)
    lr = np.exp(mis * math.log(ibd1_scale) + (1.0 - mis) * np.log((1.0 - ibd1_scale * e0_c) / (1.0 - e0_c)))
    gap = np.maximum(0.0, np.diff(cm.astype(np.float64)))
    enter = 1.0 - np.exp(-r_enter * gap)
    leave = 1.0 - np.exp(-r_exit * gap)

    state = prior
    gain = 0.0
    n = len(lr)
    alpha = np.empty(n, dtype=np.float64)
    for i in range(n):
        if i:
            state = (1.0 - state) * enter[i - 1] + state * (1.0 - leave[i - 1])
        size = 1.0 - state + lr[i] * state
        gain += math.log(size)
        state = (state * lr[i]) / size
        alpha[i] = state

    post = np.empty(n, dtype=np.float64)
    beta = 1.0
    for i in range(n - 1, -1, -1):
        a = alpha[i]
        post[i] = (a * beta) / (1.0 - a + a * beta)
        if i:
            x = lr[i] * beta
            beta = (leave[i - 1] + (1.0 - leave[i - 1]) * x) / (1.0 - enter[i - 1] + enter[i - 1] * x)
    return float(gain), post


def hmm_span(
    cm: np.ndarray,
    mis: np.ndarray,
    e0: np.ndarray,
    lo_cm: float,
    hi_cm: float,
    *,
    min_sites: int = 30,
    ibd1_scale: float = 0.75,
) -> tuple[float, float, float]:
    """Compute (gain, max_post_in_locus, span_cm_post_ge_0.5_in_locus)."""
    if len(cm) < min_sites:
        return 0.0, 0.0, 0.0
    gain, prob = two_state_ibd1_hmm(cm, mis, e0, ibd1_scale=ibd1_scale)
    in_m = (cm >= lo_cm) & (cm <= hi_cm)
    if not in_m.any():
        return gain, 0.0, 0.0
    p_in = prob[in_m]
    cm_in = cm[in_m]
    hi_m = p_in >= 0.5
    if not hi_m.any():
        return gain, float(p_in.max()), 0.0
    best_cm = 0.0
    start_i: int | None = None
    for i, flag in enumerate(hi_m.tolist()):
        if flag and start_i is None:
            start_i = i
        elif not flag and start_i is not None:
            best_cm = max(best_cm, float(cm_in[i - 1] - cm_in[start_i]))
            start_i = None
    if start_i is not None:
        best_cm = max(best_cm, float(cm_in[-1] - cm_in[start_i]))
    if len(cm_in) > 1:
        step = np.diff(cm_in)
        tot_cm = float(step[hi_m[:-1] & hi_m[1:]].sum())
    else:
        tot_cm = 0.0
    return gain, float(p_in.max()), max(best_cm, tot_cm)


def bin_continuity_audit(
    cm_f: np.ndarray,
    mis_f: np.ndarray,
    e0_f: np.ndarray,
    c0: float,
    c1: float,
    *,
    bin_cm: float = 2.0,
    min_bin_sites: int = 25,
    low_ratio_cut: float = 0.65,
) -> tuple[int, int, float, float, float]:
    """Non-overlapping genetic-bin template mismatch continuity across [c0, c1].

    Returns (n_bins, bins_low, frac_bins_low, max_bin_ratio, longest_low_cm).
    """
    edges = np.arange(c0, c1 + 1e-9, bin_cm, dtype=np.float64)
    if len(edges) < 2:
        edges = np.array([c0, c1], dtype=np.float64)
    elif c1 - edges[-1] > 0.25 * bin_cm:
        edges = np.append(edges, c1)
    else:
        edges[-1] = c1

    bin_ratios: list[float] = []
    bin_widths: list[float] = []
    for bi in range(len(edges) - 1):
        lo, hi = float(edges[bi]), float(edges[bi + 1])
        bm = (cm_f >= lo) & (cm_f <= hi) if bi == len(edges) - 2 else (cm_f >= lo) & (cm_f < hi)
        if int(bm.sum()) >= min_bin_sites:
            exp_b = float(e0_f[bm].mean())
            obs_b = float(mis_f[bm].mean())
            bin_ratios.append(obs_b / max(1e-9, exp_b))
            bin_widths.append(hi - lo)

    n_bins = len(bin_ratios)
    if n_bins == 0:
        return 0, 0, 0.0, 9.999, 0.0
    bins_low = sum(1 for r in bin_ratios if r < low_ratio_cut)
    frac_low = bins_low / n_bins
    max_r = max(bin_ratios)
    longest = 0.0
    cur = 0.0
    for r, w in zip(bin_ratios, bin_widths):
        if r < low_ratio_cut:
            cur += w
            longest = max(longest, cur)
        else:
            cur = 0.0
    return n_bins, bins_low, frac_low, max_r, longest

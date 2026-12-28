"""Experimental local haplotype mixtures for single-allele observations."""
from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np

ERROR = 0.005
DRIFT = 0.015
TEMPER = 0.25
MARKER_CAP = 2.0
BLOCK_CLIP = 6.0
EM_PRIOR = 0.92
HMM_STAY = 0.90
HMM_CAND_PRIOR = 0.50
N_EM = 4
N_QUAD = 20
COPY_PENALTY = 3.0
MAX_COPIES = 4

_GL_X, _GL_W = np.polynomial.legendre.leggauss(N_QUAD)
_THETA = 0.25 * np.pi * (_GL_X + 1.0)
_P_GRID = np.sin(_THETA) ** 2
_LOG_P = np.log(_P_GRID)
_LOG_1MP = np.log(1.0 - _P_GRID)
_LOG_JAC = np.log(0.5 * np.pi * _GL_W * np.sin(_THETA) * np.cos(_THETA))


def _check_input(dos, block, n_blocks, mu, var, is_rare):
    if (dos.ndim != 2 or not all(dos.shape) or dos.dtype.kind not in "iu"
            or np.any(dos < 0) or np.any(dos > 3)):
        raise ValueError("Expected integer dosages 0 to 3 in a nonempty person by marker matrix")
    if any(x.shape != (dos.shape[1],) for x in (mu, var, block, is_rare)):
        raise ValueError("Marker dimensions disagree")
    if (is_rare.dtype.kind != "b" or not np.isfinite(mu).all() or not np.isfinite(var).all()
            or np.any((mu < 0) | (mu > 1)) or np.any(var < 0)):
        raise ValueError("Invalid reference moments or rare marker mask")
    if (block.dtype.kind not in "iu" or block[0] < 0 or block[-1] >= n_blocks
            or np.any(block[1:] < block[:-1])):
        raise ValueError("Expected ordered, zero-based blocks in range")


def beta_quadrature(mu: np.ndarray, var: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    mu_c = np.clip(mu, 1e-5, 1.0 - 1e-5)
    v_c = np.clip(var, 1e-7, mu_c * (1.0 - mu_c) * 0.99)
    m_eff = np.clip(mu_c * (1.0 - mu_c) / v_c - 1.0, 0.5, 5000.0)
    a = m_eff * mu_c
    b = m_eff * (1.0 - mu_c)
    log_pi = (a[:, None] - 1.0) * _LOG_P[None, :] + (b[:, None] - 1.0) * _LOG_1MP[None, :] + _LOG_JAC[None, :]
    log_pi -= log_pi.max(axis=1, keepdims=True)
    pi = np.exp(log_pi)
    pi /= pi.sum(axis=1, keepdims=True)
    return _P_GRID, pi


def block_reduce(
    llrs: np.ndarray,
    block: np.ndarray,
    n_blocks: int,
    is_rare: np.ndarray | None = None,
    cap: float | None = MARKER_CAP,
) -> np.ndarray:
    if cap is not None and is_rare is not None and np.any(is_rare):
        llrs = np.array(llrs, dtype=np.float64, copy=True)
        llrs[..., is_rare] = np.clip(llrs[..., is_rare], -cap, cap)
    out = np.zeros(llrs.shape[:-1] + (n_blocks,), dtype=np.float64)
    if block.size:
        starts = np.r_[0, np.flatnonzero(block[1:] != block[:-1]) + 1]
        sums = np.add.reduceat(llrs, starts, axis=-1)
        out[..., block[starts]] = sums
    return np.clip(out * TEMPER, -BLOCK_CLIP, BLOCK_CLIP)


def hmm_smooth_2state(
    block_llr: np.ndarray,
    stay: float = HMM_STAY,
    prior: float = HMM_CAND_PRIOR,
) -> tuple[np.ndarray, np.ndarray]:
    """2-state forward-backward posteriors and exact 3-state log-space full-interval log-odds."""
    llr = np.asarray(block_llr, dtype=np.float64)
    n_b = llr.shape[-1]
    lead = llr.shape[:-1]
    t11 = stay + (1.0 - stay) * prior
    t10 = (1.0 - stay) * (1.0 - prior)
    t01 = (1.0 - stay) * prior
    t00 = stay + (1.0 - stay) * (1.0 - prior)
    T = np.array([[t00, t01], [t10, t11]])

    ev = np.stack([np.zeros_like(llr), llr], axis=-1)
    m = ev.max(axis=-1, keepdims=True)
    lik = np.exp(ev - m)
    fwd = np.empty_like(lik)
    p0 = np.array([1.0 - prior, prior])
    for b in range(n_b):
        pred = p0 if b == 0 else fwd[..., b - 1, :] @ T
        unnorm = pred * lik[..., b, :]
        fwd[..., b, :] = unnorm / unnorm.sum(axis=-1, keepdims=True)
    post = fwd.copy()
    bwd = np.ones(lead + (2,), dtype=np.float64)
    for b in range(n_b - 2, -1, -1):
        w = lik[..., b + 1, :] * bwd
        bwd = w @ T.T
        bwd /= bwd.sum(axis=-1, keepdims=True)
        post[..., b, :] *= bwd
        post[..., b, :] /= post[..., b, :].sum(axis=-1, keepdims=True)

    lt11, lt10, lt01, lt00 = math.log(t11), math.log(t10), math.log(t01), math.log(t00)
    s_pure = math.log(prior) + llr[..., 0]
    s_off = np.full(lead, math.log(1.0 - prior), dtype=np.float64)
    s_imp = np.full(lead, -np.inf, dtype=np.float64)
    for b in range(1, n_b):
        s_on_prev = np.logaddexp(s_pure, s_imp)
        next_pure = s_pure + lt11 + llr[..., b]
        next_off = np.logaddexp(s_off + lt00, s_on_prev + lt10)
        next_imp = np.logaddexp(s_off + lt01, s_imp + lt11) + llr[..., b]
        s_pure, s_off, s_imp = next_pure, next_off, next_imp
    return post[..., 1], s_pure - np.logaddexp(s_off, s_imp)


def pair_llr_matrix(
    a_dos: np.ndarray,
    b_dos: np.ndarray,
    mu: np.ndarray,
    var: np.ndarray,
    e: float = ERROR,
) -> np.ndarray:
    e00 = np.maximum(0.0, (1.0 - mu) ** 2 + var)
    e01 = np.maximum(0.0, mu * (1.0 - mu) - var)
    e11 = np.maximum(0.0, mu ** 2 + var)

    def apply_err(p00, p01, p11):
        a = 1.0 - e
        q11 = a * a * p11 + 2.0 * a * e * p01 + e * e * p00
        q00 = a * a * p00 + 2.0 * a * e * p01 + e * e * p11
        q01 = (a * a + e * e) * p01 + a * e * (p11 + p00)
        return np.clip(q00, 1e-12, 1.0), np.clip(q01, 1e-12, 1.0), np.clip(q11, 1e-12, 1.0)

    q00_0, q01_0, q11_0 = apply_err(e00, e01, e11)
    q00_1, q01_1, q11_1 = apply_err(0.25 * (1.0 - mu) + 0.75 * e00, 0.75 * e01, 0.25 * mu + 0.75 * e11)
    l00 = np.log(q00_1 / q00_0)
    l01 = np.log(q01_1 / q01_0)
    l11 = np.log(q11_1 / q11_0)

    a0, a2 = (a_dos == 0), (a_dos == 2)
    b0, b2 = (b_dos == 0), (b_dos == 2)
    return (
        (a0[:, None, :] & b0[None, :, :]) * l00[None, None, :]
        + (a2[:, None, :] & b2[None, :, :]) * l11[None, None, :]
        + ((a0[:, None, :] & b2[None, :, :]) | (a2[:, None, :] & b0[None, :, :])) * l01[None, None, :]
    )


@dataclass
class HaplotypeCopyModel:
    member_indices: np.ndarray  # indices into cluster c_dos
    contrib_w: np.ndarray       # (K_copy, n_blocks) smoothed contributor block posteriors
    p2_h1: np.ndarray           # (M,) predictive draw-1 probability given carrier
    p2_h0: np.ndarray           # (M,) predictive draw-1 probability given background
    ll2: np.ndarray             # (M,)
    ll0: np.ndarray             # (M,)
    eff_mass: float
    ll_gain: float
    prior_weight: float


@dataclass
class MultiCopyCluster:
    copies: list[HaplotypeCopyModel]
    consensus: HaplotypeCopyModel
    labels: np.ndarray          # (K,) copy index per fit contributor
    loco_gain: float            # leave-one-contributor-out LLR gain over single consensus


def fit_single_copy_em(
    c_dos: np.ndarray,
    block: np.ndarray,
    n_blocks: int,
    mu: np.ndarray,
    var: np.ndarray,
    is_rare: np.ndarray,
    member_indices: np.ndarray | None = None,
    prior_weight: float = 1.0,
    e: float = ERROR,
) -> HaplotypeCopyModel:
    """Fit a single-copy quadrature EM haplotype posterior on K >= 1 contributors."""
    _check_input(c_dos, block, n_blocks, mu, var, is_rare)
    k, _ = c_dos.shape
    p_grid, pi = beta_quadrature(mu, var)
    r_dim = len(p_grid)
    s1 = 1.0 - 2.0 * e

    q1_r = np.clip(e + s1 * 0.5 * (1.0 + p_grid), 1e-12, 1.0 - 1e-12)
    q0_r = np.clip(e + s1 * 0.5 * p_grid, 1e-12, 1.0 - 1e-12)
    qu_r = np.clip(e + s1 * p_grid, 1e-12, 1.0 - 1e-12)
    L1 = np.array([1.0 - q1_r, np.ones(r_dim), q1_r, np.ones(r_dim)])
    L0 = np.array([1.0 - q0_r, np.ones(r_dim), q0_r, np.ones(r_dim)])
    Lu = np.array([1.0 - qu_r, np.ones(r_dim), qu_r, np.ones(r_dim)])
    c_L1, c_L0, c_Lu = L1[c_dos], L0[c_dos], Lu[c_dos]

    log_pi1 = np.log(np.clip(pi * p_grid[None, :], 1e-300, 1.0))
    log_pi0 = np.log(np.clip(pi * (1.0 - p_grid[None, :]), 1e-300, 1.0))

    if k >= 2:
        cc_m = pair_llr_matrix(c_dos, c_dos, mu, var, e)
        cc_b = block_reduce(cc_m, block, n_blocks, is_rare=is_rare)
        pair_cc_tot = cc_b.sum(axis=-1)
        np.fill_diagonal(pair_cc_tot, 0.0)
        mean_cc = pair_cc_tot.sum(axis=1) / max(1, k - 1)
        w_init = np.clip(0.88 + 0.10 * np.tanh(mean_cc / 2.0), 0.78, 0.98)
        w = np.repeat(w_init[:, None], n_blocks, axis=1)
        for _ in range(N_EM):
            wm = w[:, block, None]
            log_p1 = np.log(np.clip(wm * c_L1 + (1.0 - wm) * c_Lu, 1e-300, 1.0))
            log_p0 = np.log(np.clip(wm * c_L0 + (1.0 - wm) * c_Lu, 1e-300, 1.0))
            sum1 = log_pi1 + log_p1.sum(axis=0)
            sum0 = log_pi0 + log_p0.sum(axis=0)
            loo1 = sum1[None, :, :] - log_p1
            loo0 = sum0[None, :, :] - log_p0
            mmax = np.maximum(loo1.max(axis=-1, keepdims=True), loo0.max(axis=-1, keepdims=True))
            w1 = np.exp(loo1 - mmax)
            w0 = np.exp(loo0 - mmax)
            lik_h1 = (w1 * c_L1 + w0 * c_L0).sum(axis=-1)
            lik_h0 = ((w1 + w0) * c_Lu).sum(axis=-1)
            llr_k = np.log(np.clip(lik_h1, 1e-300, None) / np.clip(lik_h0, 1e-300, None))
            blk_k = block_reduce(llr_k, block, n_blocks, is_rare=is_rare)
            w, _ = hmm_smooth_2state(blk_k, stay=HMM_STAY, prior=EM_PRIOR)
        ll_gain = float(pair_cc_tot[np.triu_indices(k, 1)].mean())
    else:
        w = np.full((1, n_blocks), 0.95, dtype=np.float64)
        ll_gain = 0.0

    wm = w[:, block, None]
    log_p1 = np.log(np.clip(wm * c_L1 + (1.0 - wm) * c_Lu, 1e-300, 1.0))
    log_p0 = np.log(np.clip(wm * c_L0 + (1.0 - wm) * c_Lu, 1e-300, 1.0))
    fin1 = log_pi1 + log_p1.sum(axis=0)
    fin0 = log_pi0 + log_p0.sum(axis=0)
    fmax = np.maximum(fin1.max(axis=-1, keepdims=True), fin0.max(axis=-1, keepdims=True))
    W1 = np.exp(fin1 - fmax)
    W0 = np.exp(fin0 - fmax)
    Z = (W1 + W0).sum(axis=-1, keepdims=True)
    W1 /= Z
    W0 /= Z

    p2_h1 = np.clip(W1 @ q1_r + W0 @ q0_r, 1e-12, 1.0 - 1e-12)
    p2_h0 = np.clip((W1 + W0) @ qu_r, 1e-12, 1.0 - 1e-12)
    return HaplotypeCopyModel(
        member_indices=np.arange(k, dtype=np.int64) if member_indices is None else np.asarray(member_indices, dtype=np.int64),
        contrib_w=w,
        p2_h1=p2_h1,
        p2_h0=p2_h0,
        ll2=np.log(p2_h1 / p2_h0),
        ll0=np.log((1.0 - p2_h1) / (1.0 - p2_h0)),
        eff_mass=float(w.mean(axis=1).sum()),
        ll_gain=ll_gain,
        prior_weight=float(prior_weight),
    )


def _deterministic_spectral_partition(sim: np.ndarray, c_k: int) -> np.ndarray:
    """Deterministic spectral embedding + farthest-point k-means for C >= 2 clusters."""
    n = len(sim)
    centered = sim - sim.mean(axis=1, keepdims=True)
    centered -= centered.mean(axis=0, keepdims=True)
    _, vecs = np.linalg.eigh(centered)
    d = min(c_k, vecs.shape[1])
    emb = vecs[:, -d:][:, ::-1]
    norms = (emb ** 2).sum(axis=1)
    centers = [emb[int(np.argmax(norms))].copy()]
    for _ in range(1, c_k):
        d2 = np.min([((emb - c[None, :]) ** 2).sum(axis=1) for c in centers], axis=0)
        centers.append(emb[int(np.argmax(d2))].copy())
    C = np.stack(centers, axis=0)
    labels = np.zeros(n, dtype=np.int64)
    for _ in range(12):
        d2 = ((emb[:, None, :] - C[None, :, :]) ** 2).sum(axis=2)
        new_l = np.argmin(d2, axis=1)
        if np.array_equal(new_l, labels):
            break
        labels = new_l
        for j in range(c_k):
            mask = labels == j
            if np.any(mask):
                C[j] = emb[mask].mean(axis=0)
    return labels


def _loco_score_partition(
    c_dos: np.ndarray,
    labels: np.ndarray,
    block: np.ndarray,
    n_blocks: int,
    mu: np.ndarray,
    var: np.ndarray,
    is_rare: np.ndarray,
    pair_tot: np.ndarray,
) -> float:
    """Evaluate a C-copy partition via leave-one-contributor-out block LLR across all K contributors."""
    total = 0.0
    for c_id in sorted(set(labels.tolist())):
        members = np.flatnonzero(labels == c_id)
        if len(members) < 2:
            return -1e18
        if len(members) == 2:
            # Exact symmetric leave-one-out for a 2-member copy is their pairwise core LLR
            total += 2.0 * float(pair_tot[members[0], members[1]])
            continue
        # For >= 3 members, score each member against EM fitted on the remaining members
        for idx_pos, m_i in enumerate(members):
            others = np.delete(members, idx_pos)
            sub_m = fit_single_copy_em(c_dos[others], block, n_blocks, mu, var, is_rare)
            t = c_dos[m_i : m_i + 1]
            m_llr = np.where(t == 2, sub_m.ll2[None, :], np.where(t == 0, sub_m.ll0[None, :], 0.0))
            b_llr = block_reduce(m_llr, block, n_blocks, is_rare=is_rare)
            total += float(b_llr.sum())
    return total


def fit_multicopy_cluster(
    c_dos: np.ndarray,
    block: np.ndarray,
    n_blocks: int,
    mu: np.ndarray,
    var: np.ndarray,
    is_rare: np.ndarray,
    max_copies: int = MAX_COPIES,
    copy_penalty: float = COPY_PENALTY,
) -> MultiCopyCluster:
    """Fit C in {1..max_copies} haplotype sub-clades without dropping fit contributors.

    Selects C maximizing leave-one-contributor-out LLR minus copy_penalty * (C - 1),
    requiring >= 2 contributors per resolved copy.
    """
    k = len(c_dos)
    consensus = fit_single_copy_em(c_dos, block, n_blocks, mu, var, is_rare, prior_weight=1.0)
    cc_m = pair_llr_matrix(c_dos, c_dos, mu, var, ERROR)
    cc_b = block_reduce(cc_m, block, n_blocks, is_rare=is_rare)
    pair_tot = cc_b.sum(axis=-1)
    np.fill_diagonal(pair_tot, 0.0)

    best_labels = np.zeros(k, dtype=np.int64)
    base_loco = _loco_score_partition(c_dos, best_labels, block, n_blocks, mu, var, is_rare, pair_tot)
    best_obj = base_loco

    c_limit = min(max_copies, k // 2)
    sim = np.clip(pair_tot, -2.0, 20.0)
    for c_k in range(2, c_limit + 1):
        labels = _deterministic_spectral_partition(sim, c_k)
        # Refine by 4 iterations of reassignment to highest mean pairwise-LLR cluster (keeping min size >= 2)
        for _ in range(4):
            changed = False
            for i in range(k):
                cur = int(labels[i])
                if int((labels == cur).sum()) <= 2:
                    continue
                scores_c = []
                for cid in range(c_k):
                    m = np.flatnonzero((labels == cid) & (np.arange(k) != i))
                    scores_c.append(float(pair_tot[i, m].mean()) if len(m) else -1e9)
                nxt = int(np.argmax(scores_c))
                if nxt != cur:
                    labels[i] = nxt
                    changed = True
            if not changed:
                break
        counts = [int((labels == cid).sum()) for cid in range(c_k)]
        if min(counts) < 2:
            continue
        loco_val = _loco_score_partition(c_dos, labels, block, n_blocks, mu, var, is_rare, pair_tot)
        obj = loco_val - copy_penalty * (c_k - 1)
        if obj > best_obj:
            best_obj = obj
            best_labels = labels.copy()

    # Build deterministic ordered copy models (sorted by descending member count, then smallest member index)
    unique_c = sorted(
        set(best_labels.tolist()),
        key=lambda cid: (-int((best_labels == cid).sum()), int(np.flatnonzero(best_labels == cid)[0])),
    )
    if len(unique_c) == 1:
        return MultiCopyCluster(
            copies=[consensus],
            consensus=consensus,
            labels=np.zeros(k, dtype=np.int64),
            loco_gain=0.0,
        )

    remap = {old: new for new, old in enumerate(unique_c)}
    remapped = np.array([remap[int(x)] for x in best_labels], dtype=np.int64)
    copies: list[HaplotypeCopyModel] = []
    for new_cid in range(len(unique_c)):
        members = np.flatnonzero(remapped == new_cid)
        copies.append(
            fit_single_copy_em(
                c_dos[members],
                block,
                n_blocks,
                mu,
                var,
                is_rare,
                member_indices=members,
                prior_weight=float(len(members)) / float(k),
            )
        )
    return MultiCopyCluster(
        copies=copies,
        consensus=consensus,
        labels=remapped,
        loco_gain=float(best_obj - base_loco + copy_penalty * (len(copies) - 1)),
    )


def score_multicopy_cluster(
    cluster: MultiCopyCluster,
    c_dos: np.ndarray,
    t_dos: np.ndarray,
    block: np.ndarray,
    n_blocks: int,
    mu: np.ndarray,
    var: np.ndarray,
    is_rare: np.ndarray,
) -> dict[str, np.ndarray]:
    """Score target rows against all fitted components, consensus, and max_pair baseline."""
    _check_input(t_dos, block, n_blocks, mu, var, is_rare)
    _check_input(c_dos, block, n_blocks, mu, var, is_rare)
    if len(cluster.labels) != len(c_dos) or cluster.consensus.ll2.shape != mu.shape:
        raise ValueError("Contributor count or marker count differs from fit")
    n_t = len(t_dos)
    n_c = len(cluster.copies)
    copy_block_llrs = np.zeros((n_t, n_c, n_blocks), dtype=np.float64)
    copy_sums = np.zeros((n_t, n_c), dtype=np.float64)
    copy_hmms = np.zeros((n_t, n_c), dtype=np.float64)
    log_priors = np.array([math.log(max(cp.prior_weight, 1e-6)) for cp in cluster.copies], dtype=np.float64)

    for ci, cp in enumerate(cluster.copies):
        m_llr = np.where(t_dos == 2, cp.ll2[None, :], np.where(t_dos == 0, cp.ll0[None, :], 0.0))
        b_llr = block_reduce(m_llr, block, n_blocks, is_rare=is_rare)
        copy_block_llrs[:, ci, :] = b_llr
        copy_sums[:, ci] = b_llr.sum(axis=-1)
        _, full_lo = hmm_smooth_2state(b_llr, stay=HMM_STAY, prior=HMM_CAND_PRIOR)
        copy_hmms[:, ci] = full_lo

    # Mixture log-sum-exp over C copies (using tempered block sums and HMM full log-odds)
    lt_sum = copy_sums + log_priors[None, :]
    ms = lt_sum.max(axis=1, keepdims=True)
    mix_sum = ms[:, 0] + np.log(np.exp(lt_sum - ms).sum(axis=1))

    lt_hmm = copy_hmms + log_priors[None, :]
    mh = lt_hmm.max(axis=1, keepdims=True)
    mix_hmm = mh[:, 0] + np.log(np.exp(lt_hmm - mh).sum(axis=1))

    # Single-consensus baseline
    cm_llr = np.where(t_dos == 2, cluster.consensus.ll2[None, :], np.where(t_dos == 0, cluster.consensus.ll0[None, :], 0.0))
    cb_llr = block_reduce(cm_llr, block, n_blocks, is_rare=is_rare)
    _, cons_hmm = hmm_smooth_2state(cb_llr, stay=HMM_STAY, prior=HMM_CAND_PRIOR)

    # Pairwise single-donor baseline across ALL K contributors
    ct_m = pair_llr_matrix(c_dos, t_dos, mu, var, ERROR)
    ct_b = block_reduce(ct_m, block, n_blocks, is_rare=is_rare)
    max_pair = ct_b.sum(axis=-1).max(axis=0)
    n_obs = ((t_dos == 0) | (t_dos == 2)).sum(axis=1)

    return {
        "copy_block_llrs": copy_block_llrs,
        "copy_sums": copy_sums,
        "copy_hmms": copy_hmms,
        "mix_sum": mix_sum,
        "mix_hmm": mix_hmm,
        "consensus_hmm": cons_hmm,
        "max_pair": max_pair,
        "pair_block_llrs": ct_b,
        "n_obs": n_obs,
    }


def loo_multicopy_alleles(
    cluster: MultiCopyCluster,
    c_dos: np.ndarray,
    t_dos: np.ndarray,
    block: np.ndarray,
    n_blocks: int,
    mu: np.ndarray,
    var: np.ndarray,
    is_rare: np.ndarray,
    alternate_profiles: np.ndarray | None = None,
) -> dict[str, np.ndarray]:
    """Leave-one-block-out allele probability predictions for C-copy mixture vs max_pair."""
    sc = score_multicopy_cluster(cluster, c_dos, t_dos, block, n_blocks, mu, var, is_rare)
    n_t = len(t_dos)
    p_ref = np.clip(mu, 1e-6, 1.0 - 1e-6)
    s1 = 1.0 - 2.0 * ERROR
    p_c2 = np.clip(ERROR + s1 * (0.25 + 0.75 * p_ref), 1e-6, 1.0 - 1e-6)
    p_c0 = np.clip(ERROR + s1 * (0.75 * p_ref), 1e-6, 1.0 - 1e-6)

    copy_p = np.stack([np.clip(cp.p2_h1, 1e-6, 1.0 - 1e-6) for cp in cluster.copies], axis=0)  # (C, M)
    if alternate_profiles is None:
        alternate = np.repeat(p_ref[None, :], len(cluster.copies), axis=0)
    else:
        alternate = np.asarray(alternate_profiles, dtype=np.float64)
        if (alternate.shape != copy_p.shape or not np.isfinite(alternate).all()
                or np.any((alternate < 0) | (alternate > 1))):
            raise ValueError("Expected an alternate probability per copy and marker")
        alternate = np.clip(alternate, 1e-6, 1.0 - 1e-6)
    log_priors = np.array([math.log(max(cp.prior_weight, 1e-6)) for cp in cluster.copies], dtype=np.float64)
    cb = sc["copy_block_llrs"]  # (N, C, B)
    ctot = sc["copy_sums"]      # (N, C)
    pb = sc["pair_block_llrs"]  # (K, N, B)
    ptot = pb.sum(axis=-1)      # (K, N)

    p_mp_loo = np.repeat(p_ref[None, :], n_t, axis=0)
    p_mc_loo = np.repeat(p_ref[None, :], n_t, axis=0)
    p_alt_loo = np.repeat(p_ref[None, :], n_t, axis=0)

    for b in range(n_blocks):
        mask_b = block == b
        if not np.any(mask_b):
            continue
        loo_p = ptot - pb[:, :, b]
        best_c = np.argmax(loo_p, axis=0)
        for ti in range(n_t):
            cd = c_dos[best_c[ti], mask_b]
            p_mp_loo[ti, mask_b] = np.where(cd == 2, p_c2[mask_b], np.where(cd == 0, p_c0[mask_b], p_ref[mask_b]))

        loo_c = ctot - cb[:, :, b] + log_priors[None, :]
        mc = loo_c.max(axis=1, keepdims=True)
        wc = np.exp(loo_c - mc)
        wc /= np.maximum(wc.sum(axis=1, keepdims=True), 1e-300)
        p_mc_loo[:, mask_b] = np.clip(wc @ copy_p[:, mask_b], 1e-6, 1.0 - 1e-6)
        p_alt_loo[:, mask_b] = np.clip(wc @ alternate[:, mask_b], 1e-6, 1.0 - 1e-6)

    return {
        "ref": np.repeat(p_ref[None, :], n_t, axis=0),
        "consensus": np.repeat(np.clip(cluster.consensus.p2_h1, 1e-6, 1.0 - 1e-6)[None, :], n_t, axis=0),
        "max_pair_loo": p_mp_loo,
        "multicopy_loo": p_mc_loo,
        "alternate_loo": p_alt_loo,
    }

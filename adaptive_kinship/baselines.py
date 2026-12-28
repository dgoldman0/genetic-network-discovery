"""Leave-one-chromosome-out (LOCO) ridge PCA, Armijo-backtracked logistic regression, and controls."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

import numpy as np

from .packed import unpack_dosage

DEFAULT_PCA_COMPONENTS = 10


@dataclass
class PCAModel:
    cols: np.ndarray
    mu: np.ndarray
    sd: np.ndarray
    V: np.ndarray
    singular_values: np.ndarray
    variance_explained: np.ndarray
    excluded_chroms: tuple[int, ...]


def _dosage_to_allele_frac(raw: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    obs = raw != 3
    g = np.where(raw == 2, 1.0, np.where(raw == 1, 0.5, 0.0))
    return g, obs


def fit_loco_pca(
    packed: np.ndarray,
    tv_map: dict[int, tuple[np.ndarray, np.ndarray]],
    ref_rows: np.ndarray,
    exclude_chroms: Iterable[int] = (),
    n_components: int = DEFAULT_PCA_COMPONENTS,
    bin_cm: float = 0.25,
    min_cover: float = 0.40,
    min_maf: float = 0.05,
) -> PCAModel:
    """Fit top K ancestry PCs strictly on reference rows excluding specified chromosomes."""
    excl = tuple(sorted(int(c) for c in exclude_chroms))
    excl_set = set(excl)
    ref_rows = np.asarray(ref_rows, dtype=np.int64)
    selected_cols: list[int] = []
    selected_mu: list[float] = []

    for c in sorted(tv_map):
        if c in excl_set:
            continue
        cm, cols = tv_map[c]
        if len(cols) == 0:
            continue
        raw = unpack_dosage(packed, ref_rows, cols)
        g, obs = _dosage_to_allele_frac(raw)
        n_obs = obs.sum(axis=0)
        cover = n_obs / max(1, len(ref_rows))
        mu = (g * obs).sum(axis=0) / np.maximum(n_obs, 1)
        maf = np.minimum(mu, 1.0 - mu)
        elig = (cover >= min_cover) & (maf >= min_maf)
        if not np.any(elig):
            continue
        best_by_bin: dict[int, tuple[float, int, int]] = {}
        for j in np.flatnonzero(elig):
            b = int(np.floor(cm[j] / bin_cm))
            cand = (float(cover[j]), -int(cols[j]), int(j))
            prev = best_by_bin.get(b)
            if prev is None or cand > prev:
                best_by_bin[b] = cand
        for b in sorted(best_by_bin):
            j = best_by_bin[b][2]
            selected_cols.append(int(cols[j]))
            selected_mu.append(float(mu[j]))

    if len(selected_cols) < n_components * 10:
        raise ValueError(f"Too few PCA markers outside {excl}: {len(selected_cols)}")
    pca_cols = np.array(selected_cols, dtype=np.int64)
    mu_arr = np.array(selected_mu, dtype=np.float64)
    sd_arr = np.sqrt(np.clip(mu_arr * (1.0 - mu_arr), 1e-6, None))

    raw_ref = unpack_dosage(packed, ref_rows, pca_cols)
    g_ref, obs_ref = _dosage_to_allele_frac(raw_ref)
    Z = np.where(obs_ref, (g_ref - mu_arr[None, :]) / sd_arr[None, :], 0.0)
    Z -= Z.mean(axis=0, keepdims=True)
    if Z.shape[0] <= Z.shape[1]:
        G = Z @ Z.T
        eigvals, U_all = np.linalg.eigh(G)
        k = min(n_components, Z.shape[0])
        w_k = np.maximum(eigvals[-k:][::-1], 0.0)
        s = np.sqrt(w_k)
        U_k = U_all[:, -k:][:, ::-1]
        V = (Z.T @ U_k) / np.maximum(s[None, :], 1e-12)
        norms = np.linalg.norm(V, axis=0, keepdims=True)
        V = V / np.maximum(norms, 1e-12)
        total_var = float(np.maximum(eigvals, 0.0).sum())
    else:
        _, s_all, vt = np.linalg.svd(Z, full_matrices=False)
        k = min(n_components, vt.shape[0])
        s = s_all[:k].copy()
        V = vt[:k].T.copy()
        total_var = float((s_all ** 2).sum())
    for j in range(k):
        idx = int(np.argmax(np.abs(V[:, j])))
        if V[idx, j] < 0.0:
            V[:, j] = -V[:, j]
    return PCAModel(
        cols=pca_cols,
        mu=mu_arr,
        sd=sd_arr,
        V=V,
        singular_values=s[:k].copy(),
        variance_explained=(s[:k] ** 2) / max(total_var, 1e-12),
        excluded_chroms=excl,
    )


def fit_loco_pca_suite(
    packed: np.ndarray,
    tv_map: dict[int, tuple[np.ndarray, np.ndarray]],
    ref_rows: np.ndarray,
    target_chroms: Iterable[int],
    n_components: int = DEFAULT_PCA_COMPONENTS,
    bin_cm: float = 0.25,
    min_cover: float = 0.40,
    min_maf: float = 0.05,
) -> dict[int, PCAModel]:
    """Compute exact leave-one-chromosome-out PCAs for all target chromosomes using per-chrom Gram subtraction."""
    ref_rows = np.asarray(ref_rows, dtype=np.int64)
    n_ref = len(ref_rows)
    chrom_blocks: dict[int, tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}
    G_total = np.zeros((n_ref, n_ref), dtype=np.float64)

    for c in sorted(tv_map):
        cm, cols = tv_map[c]
        if len(cols) == 0:
            continue
        raw = unpack_dosage(packed, ref_rows, cols)
        g, obs = _dosage_to_allele_frac(raw)
        n_obs = obs.sum(axis=0)
        cover = n_obs / max(1, n_ref)
        mu = (g * obs).sum(axis=0) / np.maximum(n_obs, 1)
        maf = np.minimum(mu, 1.0 - mu)
        elig = (cover >= min_cover) & (maf >= min_maf)
        if not np.any(elig):
            continue
        best_by_bin: dict[int, tuple[float, int, int]] = {}
        for j in np.flatnonzero(elig):
            b = int(np.floor(cm[j] / bin_cm))
            cand = (float(cover[j]), -int(cols[j]), int(j))
            prev = best_by_bin.get(b)
            if prev is None or cand > prev:
                best_by_bin[b] = cand
        js = np.array([best_by_bin[b][2] for b in sorted(best_by_bin)], dtype=np.int64)
        c_cols = cols[js].astype(np.int64)
        c_mu = mu[js].astype(np.float64)
        c_sd = np.sqrt(np.clip(c_mu * (1.0 - c_mu), 1e-6, None))
        Z_c = np.where(obs[:, js], (g[:, js] - c_mu[None, :]) / c_sd[None, :], 0.0)
        Z_c -= Z_c.mean(axis=0, keepdims=True)
        G_c = Z_c @ Z_c.T
        G_total += G_c
        chrom_blocks[c] = (c_cols, c_mu, c_sd, Z_c, G_c)

    out: dict[int, PCAModel] = {}
    for c_excl in sorted({int(c) for c in target_chroms}):
        kept = [c for c in sorted(chrom_blocks) if c != c_excl]
        if not kept:
            raise ValueError(f"No eligible PCA markers outside chromosome {c_excl}")
        pca_cols = np.concatenate([chrom_blocks[c][0] for c in kept])
        mu_arr = np.concatenate([chrom_blocks[c][1] for c in kept])
        sd_arr = np.concatenate([chrom_blocks[c][2] for c in kept])
        if len(pca_cols) < n_components * 10:
            raise ValueError(f"Too few PCA markers outside ({c_excl},): {len(pca_cols)}")
        G_loco = G_total - chrom_blocks[c_excl][4] if c_excl in chrom_blocks else G_total
        eigvals, U_all = np.linalg.eigh(G_loco)
        k = min(n_components, n_ref)
        w_k = np.maximum(eigvals[-k:][::-1], 0.0)
        s = np.sqrt(w_k)
        U_k = U_all[:, -k:][:, ::-1]
        V_parts = [(chrom_blocks[c][3].T @ U_k) / np.maximum(s[None, :], 1e-12) for c in kept]
        V = np.vstack(V_parts)
        V /= np.maximum(np.linalg.norm(V, axis=0, keepdims=True), 1e-12)
        for j in range(k):
            idx = int(np.argmax(np.abs(V[:, j])))
            if V[idx, j] < 0.0:
                V[:, j] = -V[:, j]
        total_var = float(np.maximum(eigvals, 0.0).sum())
        out[c_excl] = PCAModel(
            cols=pca_cols,
            mu=mu_arr,
            sd=sd_arr,
            V=V,
            singular_values=s.copy(),
            variance_explained=(s ** 2) / max(total_var, 1e-12),
            excluded_chroms=(c_excl,),
        )
    return out


def project_pca_ridge(
    packed: np.ndarray,
    rows: np.ndarray,
    model: PCAModel,
    lam: float = 0.01,
    chunk_size: int = 256,
) -> tuple[np.ndarray, np.ndarray]:
    """Observed-marker ridge projection avoiding low-coverage shrinkage toward origin."""
    rows = np.asarray(rows, dtype=np.int64)
    n = len(rows)
    k = model.V.shape[1]
    scores = np.zeros((n, k), dtype=np.float64)
    coverage = np.zeros(n, dtype=np.float64)
    V = model.V
    VV = (V[:, :, None] * V[:, None, :]).reshape(V.shape[0], k * k)
    eye = lam * np.eye(k, dtype=np.float64)[None, :, :]

    for start in range(0, n, chunk_size):
        end = min(n, start + chunk_size)
        raw = unpack_dosage(packed, rows[start:end], model.cols)
        g, obs = _dosage_to_allele_frac(raw)
        obs_f = obs.astype(np.float64)
        coverage[start:end] = obs_f.mean(axis=1)
        Z = np.where(obs, (g - model.mu[None, :]) / model.sd[None, :], 0.0)
        A = (obs_f @ VV).reshape(end - start, k, k) + eye
        rhs = Z @ V
        scores[start:end] = np.linalg.solve(A, rhs[:, :, None])[:, :, 0]
    return scores, coverage


def tech_design_matrix(pcs: np.ndarray, assay: np.ndarray, coverage: np.ndarray) -> np.ndarray:
    assay = np.asarray(assay, dtype=np.int64)
    cov = np.asarray(coverage, dtype=np.float64)
    return np.hstack([
        np.asarray(pcs, dtype=np.float64),
        (assay == 1).astype(np.float64)[:, None],
        (assay == 2).astype(np.float64)[:, None],
        cov[:, None],
    ])


def _sigmoid(x: np.ndarray) -> np.ndarray:
    return 1.0 / (1.0 + np.exp(-np.clip(x, -35.0, 35.0)))


def expected_binary_brier(y: np.ndarray, p: np.ndarray, w: np.ndarray | None = None) -> float:
    y = np.asarray(y, dtype=np.float64)
    p = np.clip(np.asarray(p, dtype=np.float64), 1e-12, 1.0 - 1e-12)
    loss = y * (1.0 - p) ** 2 + (1.0 - y) * (p ** 2)
    if w is None:
        return float(loss.mean()) if len(loss) else float("nan")
    w_arr = np.asarray(w, dtype=np.float64)
    denom = float(w_arr.sum())
    return float((w_arr * loss).sum() / denom) if denom > 0 else float("nan")


@dataclass
class LogisticModel:
    beta: np.ndarray
    mean: np.ndarray
    scale: np.ndarray
    deviance: float

    def predict(self, X: np.ndarray) -> np.ndarray:
        X = np.asarray(X, dtype=np.float64)
        if X.ndim == 1:
            X = X[:, None]
        if X.shape[1] == 0:
            eta = np.full(X.shape[0], self.beta[0], dtype=np.float64)
        else:
            Xs = (X - self.mean[None, :]) / self.scale[None, :]
            eta = self.beta[0] + Xs @ self.beta[1:]
        return _sigmoid(eta)


def fit_logistic_ridge(
    X: np.ndarray,
    y: np.ndarray,
    w: np.ndarray | None = None,
    lam: float = 1.0,
    max_iter: int = 25,
) -> LogisticModel:
    """Strictly convex L2-regularized logistic regression with Armijo backtracking line search."""
    X = np.asarray(X, dtype=np.float64)
    if X.ndim == 1:
        X = X[:, None]
    y = np.clip(np.asarray(y, dtype=np.float64), 0.0, 1.0)
    n, d = X.shape
    w_arr = np.ones(n, dtype=np.float64) if w is None else np.asarray(w, dtype=np.float64)
    w_sum = max(float(w_arr.sum()), 1e-12)

    p0 = float(np.clip(((w_arr * y).sum() + 0.5) / (w_sum + 1.0), 1e-6, 1.0 - 1e-6))
    if d == 0:
        beta = np.array([np.log(p0 / (1.0 - p0))], dtype=np.float64)
        eta0 = np.full(n, beta[0], dtype=np.float64)
        dev = 2.0 * float((w_arr * (np.logaddexp(0.0, eta0) - y * eta0)).sum())
        return LogisticModel(beta=beta, mean=np.zeros(0), scale=np.ones(0), deviance=dev)

    mean = (w_arr[:, None] * X).sum(axis=0) / w_sum
    var = (w_arr[:, None] * (X - mean[None, :]) ** 2).sum(axis=0) / w_sum
    scale = np.where(var > 1e-12, np.sqrt(var), 1.0)
    Xs = (X - mean[None, :]) / scale[None, :]
    Xd = np.column_stack([np.ones(n, dtype=np.float64), Xs])

    beta = np.zeros(d + 1, dtype=np.float64)
    beta[0] = np.log(p0 / (1.0 - p0))
    pen_diag = np.r_[1e-8, np.full(d, lam, dtype=np.float64)]
    pen = np.diag(pen_diag)

    def objective(b_vec: np.ndarray) -> float:
        eta = np.clip(Xd @ b_vec, -35.0, 35.0)
        return float((w_arr * (np.logaddexp(0.0, eta) - y * eta)).sum()) + 0.5 * float((pen_diag * (b_vec ** 2)).sum())

    cur_obj = objective(beta)
    for _ in range(max_iter):
        p = _sigmoid(Xd @ beta)
        wt = np.maximum(w_arr * p * (1.0 - p), 1e-9)
        grad = Xd.T @ (w_arr * (p - y)) + pen_diag * beta
        hess = (Xd.T * wt[None, :]) @ Xd + pen
        try:
            direction = -np.linalg.solve(hess, grad)
        except np.linalg.LinAlgError:
            break
        slope = float(grad @ direction)
        if slope >= -1e-12:
            break
        alpha = 1.0
        accepted = False
        for _ in range(20):
            cand = beta + alpha * direction
            cand_obj = objective(cand)
            if cand_obj <= cur_obj + 1e-4 * alpha * slope:
                beta = cand
                cur_obj = cand_obj
                accepted = True
                break
            alpha *= 0.5
        if not accepted or float(np.max(np.abs(alpha * direction))) < 1e-7:
            break

    eta_hat = np.clip(Xd @ beta, -35.0, 35.0)
    dev = 2.0 * float((w_arr * (np.logaddexp(0.0, eta_hat) - y * eta_hat)).sum())
    return LogisticModel(beta=beta, mean=mean, scale=scale, deviance=dev)


def auc_score(y_true: np.ndarray, scores: np.ndarray) -> float:
    y = np.asarray(y_true, dtype=bool)
    s = np.asarray(scores, dtype=np.float64)
    n_pos, n_neg = int(y.sum()), int((~y).sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    order = np.argsort(s, kind="mergesort")
    s_sorted, y_sorted = s[order], y[order]
    ranks = np.empty(len(s), dtype=np.float64)
    i = 0
    while i < len(s):
        j = i + 1
        while j < len(s) and s_sorted[j] == s_sorted[i]:
            j += 1
        ranks[i:j] = 0.5 * (i + j - 1) + 1.0
        i = j
    return float((float(ranks[y_sorted].sum()) - 0.5 * n_pos * (n_pos + 1)) / (n_pos * n_neg))


def build_pc_strata(
    pcs: np.ndarray,
    assay: np.ndarray,
    coverage: np.ndarray,
    target_size: int = 16,
    n_pc_dims: int = 4,
) -> tuple[np.ndarray, int]:
    n = len(pcs)
    assay = np.asarray(assay, dtype=np.int64)
    cov = np.asarray(coverage, dtype=np.float64)
    if target_size < 1 or n_pc_dims < 1 or pcs.ndim != 2 or not pcs.shape[1]:
        raise ValueError("Expected positive group size and nonempty PC dimensions")
    if assay.shape != (n,) or cov.shape != (n,):
        raise ValueError("Assay and coverage must match the PC rows")
    labels = np.empty(n, dtype=np.int64)
    next_label = 0

    def split_bucket(indices: np.ndarray, depth: int) -> None:
        nonlocal next_label
        if len(indices) < 2 * target_size:
            labels[indices] = next_label
            next_label += 1
            return
        dim = depth % min(n_pc_dims, pcs.shape[1])
        order = indices[np.argsort(pcs[indices, dim], kind="mergesort")]
        mid = len(order) // 2
        split_bucket(order[:mid], depth + 1)
        split_bucket(order[mid:], depth + 1)

    for a_val in sorted(set(assay.tolist())):
        a_idx = np.flatnonzero(assay == a_val)
        if len(a_idx) < 2 * target_size:
            split_bucket(a_idx, 0)
            continue
        order = a_idx[np.argsort(cov[a_idx], kind="mergesort")]
        n_groups = 3 if len(order) >= 3 * target_size else 2
        for g in range(n_groups):
            lo, hi = (g * len(order)) // n_groups, ((g + 1) * len(order)) // n_groups
            split_bucket(order[lo:hi], 0)

    counts = np.bincount(labels)
    return labels, int(counts[counts > 1].sum())


def permute_within_strata(rng: np.random.Generator, labels: np.ndarray) -> np.ndarray:
    labels = np.asarray(labels, dtype=np.int64)
    ordered = np.argsort(labels, kind="mergesort")
    out = np.empty(len(labels), dtype=np.int64)
    out[ordered] = ordered[np.lexsort((rng.random(len(labels)), labels[ordered]))]
    return out

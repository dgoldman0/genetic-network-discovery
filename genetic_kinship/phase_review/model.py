"""Pure-NumPy factored inheritance-state and phase-orientation likelihood models.

Ported from Study 38/40 (commit c1caf83) with four mandatory hardening fixes:
  1. Bounded LUT cache (@lru_cache(maxsize=16)) and strict 0 < error < 0.5 guard.
  2. Explicit per-bin `bin_orientable` mass and gated `bin_col0` (NaN when unsupported).
  3. Full multi-phased FHMM switch accounting across every phased column (`PPS` fix)
     including exact `N_asym -> N_asym` two-slice transitions.
  4. Exact nonshared-side state posterior summaries for identifiability diagnostics,
     plus explicit cutpoint posterior vectors for open-flank interval handling.
"""
from __future__ import annotations

from collections.abc import Sequence
from functools import lru_cache
from itertools import combinations, product
import math

import numpy as np

from .validate import LAYOUTS

HYPOTHESES = (
    "continuous",
    "phase_error",
    "genuine_boundary",
    "combined",
    "background_subgroup",
)
CLASSES = HYPOTHESES + ("unresolved",)


def signature(rows: tuple[tuple[int, int], ...]) -> tuple[int, ...]:
    """Identify each founder copy by the bitmask of its carriers."""
    return tuple(
        sorted(
            sum(1 << i for i, row in enumerate(rows) if label in row)
            for label in set().union(*rows)
        )
    )


def assignments(n: int) -> list[tuple[tuple[int, int], ...]]:
    """Canonical unlabeled local IBD graphs on n diploid people (excluding self-loops)."""
    options: dict[tuple[int, ...], tuple[tuple[int, int], ...]] = {(): ()}
    for _ in range(n):
        more: dict[tuple[int, ...], tuple[tuple[int, int], ...]] = {}
        for rows in options.values():
            k = len(set().union(*rows)) if rows else 0
            for a, b in combinations(range(k + 2), 2):
                if b == k + 1 and a != k:
                    continue
                r = rows + ((a, b),)
                more.setdefault(signature(r), r)
        options = more
    return list(options.values())


def channels(diploid: bool, err: float) -> np.ndarray:
    """Single-site observation error channel for diploid dosage or single-allele draw."""
    a = 1.0 - err
    if diploid:
        return np.array(
            [
                [a * a, 2.0 * err * a, err * err],
                [a * err, a * a + err * err, a * err],
                [err * err, 2.0 * err * a, a * a],
            ],
            dtype=np.float64,
        )
    return np.array([[a, err], [0.5, 0.5], [err, a]], dtype=np.float64)


def grid(freq: np.ndarray) -> np.ndarray:
    """Map allele frequencies onto the 99-point 0.01..0.99 lookup grid (0..98)."""
    return np.clip(np.rint(np.asarray(freq, dtype=np.float64) * 100.0).astype(np.int32), 1, 99) - 1


def _carriers(rows: tuple[tuple[int, int], ...], label: int) -> int:
    return sum(1 << i for i, row in enumerate(rows) if label in row)


def _lse(arr: np.ndarray | list[float], axis: int | tuple[int, ...] = -1) -> np.ndarray:
    """Numerically stable logsumexp returning -inf on all-(-inf) slices."""
    arr = np.asarray(arr, dtype=np.float64)
    axes = (axis,) if isinstance(axis, int) else tuple(axis)
    norm_axes = tuple(a % arr.ndim for a in axes)
    if any(arr.shape[a] == 0 for a in norm_axes):
        out_shape = [s for i, s in enumerate(arr.shape) if i not in norm_axes]
        return np.full(out_shape, -np.inf, dtype=np.float64)
    m = np.max(arr, axis=norm_axes, keepdims=True)
    finite = np.isfinite(m)
    safe = np.where(finite, arr - np.where(finite, m, 0.0), -np.inf)
    s = np.sum(np.exp(safe), axis=norm_axes, keepdims=True)
    with np.errstate(divide="ignore"):
        res = np.where(finite & (s > 0.0), m + np.log(s), -np.inf)
    return np.squeeze(res, axis=norm_axes)


def _acc_lse(arr: np.ndarray, axis: int = 0) -> np.ndarray:
    return np.logaddexp.accumulate(arr, axis=axis)


def _logsubexp(a: float, b: float) -> float:
    """Stable log(max(0, exp(a) - exp(b)))."""
    if not np.isfinite(a):
        return -np.inf
    if not np.isfinite(b):
        return float(a)
    if b >= a - 1e-12:
        return -np.inf
    return float(a + math.log1p(-math.exp(b - a)))


def credible_interval(probs: np.ndarray, edges_cm: np.ndarray, level: float = 0.90) -> dict[str, float | int]:
    """Equal-tailed central credible interval and MAP/mean from a cutpoint posterior."""
    p = np.asarray(probs, dtype=np.float64)
    total = float(p.sum())
    if total <= 0.0 or not np.isfinite(total) or len(edges_cm) == 0:
        return dict(
            map_cm=float("nan"),
            mean_cm=float("nan"),
            ci_lo=float("nan"),
            ci_hi=float("nan"),
            ci_width=float("nan"),
            lo_idx=-1,
            hi_idx=-1,
        )
    p = p / total
    cdf = np.cumsum(p)
    alpha = (1.0 - level) / 2.0
    lo_idx = min(int(np.searchsorted(cdf, alpha)), len(edges_cm) - 1)
    hi_idx = min(int(np.searchsorted(cdf, 1.0 - alpha)), len(edges_cm) - 1)
    return dict(
        map_cm=float(edges_cm[int(np.argmax(p))]),
        mean_cm=float(np.dot(p, edges_cm)),
        ci_lo=float(edges_cm[lo_idx]),
        ci_hi=float(edges_cm[hi_idx]),
        ci_width=float(edges_cm[hi_idx] - edges_cm[lo_idx]),
        lo_idx=lo_idx,
        hi_idx=hi_idx,
    )


class FactoredModel:
    """Site-likelihood tables and factored inference for a P/D/S layout."""

    def __init__(self, layout: str, error: float = 0.01) -> None:
        if not isinstance(layout, str) or layout not in LAYOUTS:
            raise ValueError(f"Unsupported layout {layout!r}; expected one of {LAYOUTS}")
        if isinstance(error, bool) or not isinstance(error, (int, float, np.integer, np.floating)):
            raise ValueError(f"error must be a finite float in (0, 0.5), got {error!r}")
        err_f = float(error)
        if not (np.isfinite(err_f) and 0.0 < err_f < 0.5):
            raise ValueError(f"error must satisfy 0 < error < 0.5, got {err_f}")

        self.layout = layout
        self.error = err_f
        self.n = len(layout)
        self.phased_cols = tuple(i for i, k in enumerate(layout) if k == "P")
        self.k_phased = len(self.phased_cols)
        if self.k_phased < 1 or self.phased_cols[0] != 0:
            raise ValueError("FactoredModel requires column 0 to be phased ('P')")
        self.n_phi = 1 << self.k_phased

        base_states = assignments(self.n)
        # Preserve physical-copy continuity across single-participant crossovers:
        # for noncommon opposite-copy bridges on a phased participant (where both
        # copies connect to distinct nonempty partner subsets), retain both
        # copy-0-preserving orientations so a single crossover in either partner
        # is represented under constant phase orientation (M2) without forcing
        # a coincident phase switch (M3).
        expanded: list[tuple[tuple[int, int], ...]] = []
        seen_rows: set[tuple[tuple[int, int], ...]] = set()
        for r in base_states:
            if r not in seen_rows:
                expanded.append(r)
                seen_rows.add(r)
            if set.intersection(*map(set, r)):
                continue
            for col in self.phased_cols:
                a, b = r[col]
                sa = {i for i in range(self.n) if i != col and a in r[i]}
                sb = {i for i in range(self.n) if i != col and b in r[i]}
                if sa and sb and sa != sb:
                    swapped = r[:col] + ((b, a),) + r[col + 1 :]
                    if swapped not in seen_rows:
                        expanded.append(swapped)
                        seen_rows.add(swapped)

        self.states = tuple(expanded)
        self.n_states = len(self.states)
        self.names = tuple(
            "/".join("".join(chr(65 + x) for x in person) for person in r)
            for r in self.states
        )

        self.is_common = np.zeros(self.n_states, dtype=bool)
        self.asym = np.zeros((self.n_states, self.k_phased), dtype=bool)
        self.common_side = np.full((self.n_states, self.k_phased), -2, dtype=int)
        self.absent: tuple[list[int], ...] = tuple([] for _ in range(self.n))
        self.opposite_bridge = np.zeros(self.n_states, dtype=bool)
        self.phased_dropout = np.zeros(self.n_states, dtype=bool)

        for j, r in enumerate(self.states):
            common = set.intersection(*map(set, r))
            if common:
                self.is_common[j] = True
            for slot, col in enumerate(self.phased_cols):
                a, b = r[col]
                self.asym[j, slot] = _carriers(r, a) != _carriers(r, b)
                if len(common) == 1:
                    c0 = next(iter(common))
                    self.common_side[j, slot] = r[col].index(c0)
                elif len(common) == 2:
                    self.common_side[j, slot] = -1
            for i, pair in enumerate(r):
                others = r[:i] + r[i + 1 :]
                if set(pair).isdisjoint(set().union(*others)) and set.intersection(*map(set, others)):
                    self.absent[i].append(j)
                    if i in self.phased_cols:
                        self.phased_dropout[j] = True
            if not common:
                for col in self.phased_cols:
                    a0, b0 = r[col]
                    left_c = {i for i, row in enumerate(r) if i != col and a0 in row}
                    right_c = {i for i, row in enumerate(r) if i != col and b0 in row}
                    if left_c and right_c and len(left_c | right_c) > 1:
                        self.opposite_bridge[j] = True
                        break

        self.C = np.flatnonzero(self.is_common)
        self.N = np.flatnonzero(~self.is_common)
        self.C_asym = tuple(np.flatnonzero(self.is_common & self.asym[:, r]) for r in range(self.k_phased))
        self.N_asym = tuple(np.flatnonzero((~self.is_common) & self.asym[:, r]) for r in range(self.k_phased))
        self.null = next(i for i, r in enumerate(self.states) if len(signature(r)) == 2 * self.n)

        # Position of each state inside N (for exact nonshared-side posterior summaries).
        self._n_pos = np.full(self.n_states, -1, dtype=int)
        self._n_pos[self.N] = np.arange(len(self.N), dtype=int)
        self.n_is_phased_dropout = self.phased_dropout[self.N]
        self.n_is_unorientable_p0 = ~self.asym[self.N, 0]
        self.n_is_opposite_bridge = self.opposite_bridge[self.N]

        # Build exact single-site likelihood table: (99 * alphabet_size, n_states, n_phi).
        sizes = [{"P": 4, "D": 3, "S": 2}[k] for k in layout]
        self.strides = np.array([int(np.prod(sizes[i + 1 :])) for i in range(self.n)], dtype=np.int64)
        self.size = int(np.prod(sizes))
        f = np.arange(1, 100, dtype=np.float64)[:, None] / 100.0
        a = 1.0 - self.error
        e = self.error
        ordered = np.kron(np.array([[a, e], [e, a]]), np.array([[a, e], [e, a]]))
        dip_ch = channels(True, self.error)
        hap_ch = channels(False, self.error)

        lut = np.empty((99, self.size, self.n_states, self.n_phi), dtype=np.float64)
        phased_map = {col: slot for slot, col in enumerate(self.phased_cols)}
        for j, r in enumerate(self.states):
            count = len(signature(r))
            h = np.array(list(product([0, 1], repeat=count)), dtype=np.int8)
            ones = h.sum(axis=1)
            prior = (f ** ones) * ((1.0 - f) ** (count - ones))
            for phi in range(self.n_phi):
                mass = np.ones((len(h), 1), dtype=np.float64)
                for col, (kind, pair) in enumerate(zip(layout, r)):
                    if kind == "P":
                        slot = phased_map[col]
                        p0, p1 = (pair[1], pair[0]) if ((phi >> slot) & 1) else pair
                        obs = ordered[2 * h[:, p0] + h[:, p1]]
                    elif kind == "D":
                        obs = dip_ch[h[:, pair[0]] + h[:, pair[1]]]
                    else:
                        obs = hap_ch[h[:, pair[0]] + h[:, pair[1]]]
                    mass = (mass[:, :, None] * obs[:, None, :]).reshape(len(h), -1)
                lut[:, :, j, phi] = prior @ mass

        if not np.allclose(lut.sum(axis=1), 1.0, rtol=1e-10):
            raise RuntimeError("Single-site emission table failed normalization check")
        null_p = lut[:, :, self.null : self.null + 1, 0:1]
        self.log = np.log(lut / null_p).reshape(-1, self.n_states, self.n_phi)
        self.log.setflags(write=False)
        ratio = lut / null_p
        self.blind = np.log(ratio.mean(axis=3)).reshape(-1, self.n_states)
        self.blind.setflags(write=False)

    def site_llrs(self, y: np.ndarray, f: np.ndarray) -> np.ndarray:
        """Exact single-site log-likelihood ratios for complete-observation rows."""
        yk = np.asarray(y, dtype=np.int64)
        ids = grid(f) * self.size + yk @ self.strides
        return self.log[ids]

    def evidence(
        self,
        y: np.ndarray,
        f: np.ndarray,
        tv: np.ndarray,
        x: np.ndarray,
        n_bins: int,
    ) -> tuple[np.ndarray, bool, np.ndarray, np.ndarray]:
        """Aggregate log-likelihood ratios into (2, n_bins, n_states, n_phi).

        Returns `(counts, eligible, E, half_counts)` where `counts` has shape
        `(2, n_bins)` (`[ts, tv]`) and `half_counts` has shape `(2, 2)`.
        """
        if n_bins < 2:
            raise ValueError(f"n_bins must be >= 2, got {n_bins}")
        keep = (y >= 0).all(axis=1)
        yk = y[keep].astype(np.int64, copy=False)
        fk = f[keep]
        tvk = tv[keep].astype(np.int64, copy=False)
        xk = x[keep]

        ids = grid(fk) * self.size + yk @ self.strides
        bin_idx = np.clip(np.floor(xk * n_bins).astype(np.int64), 0, n_bins - 1)
        flat_bins = n_bins * tvk + bin_idx
        counts = np.bincount(flat_bins, minlength=2 * n_bins).reshape(2, n_bins)

        # Study 39/40 eligibility rule: >= 16 per class and >= 2 per half per class.
        half_bins = 2 * tvk + (xk >= 0.5).astype(np.int64)
        half_counts = np.bincount(half_bins, minlength=4).reshape(2, 2)
        ts = int(half_counts[0].sum())
        trans = int(half_counts[1].sum())
        eligible = min(ts, trans) >= 16 and int(half_counts.min()) >= 2

        order = np.argsort(flat_bins, kind="stable")
        ix = ids[order]
        nonempty = np.flatnonzero(counts.ravel())
        start = np.cumsum(counts.ravel()[nonempty]) - counts.ravel()[nonempty]
        E = np.zeros((2 * n_bins, self.n_states, self.n_phi), dtype=np.float64)
        if len(ix):
            E[nonempty] = np.add.reduceat(self.log[ix], start, axis=0)
        return counts, eligible, E.reshape(2, n_bins, self.n_states, self.n_phi), half_counts

    # ------------------------------------------------------------------
    # Exact O(B * S) cutpoint-marginalized sum-product DP
    # ------------------------------------------------------------------
    def _prefixes(self, L: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        B = L.shape[0]
        prefix = np.zeros((B + 1, self.n_states, self.n_phi), dtype=np.float64)
        prefix[1:] = np.cumsum(L, axis=0)
        total = prefix[B]
        suffix = total[None, :, :] - prefix
        return prefix, suffix, total

    def _combined_dir_sumprod(
        self,
        prefix: np.ndarray,
        suffix: np.ndarray,
        Z_left: np.ndarray,
        Z_right: np.ndarray,
        Z_left_asym: tuple[np.ndarray, ...],
        Z_right_asym: tuple[np.ndarray, ...],
        track_nonshared_side: str | None = None,
    ) -> tuple[np.ndarray, np.ndarray, dict[str, float], int, np.ndarray | None]:
        """Exact O(B * S) sum-product for one boundary direction (left->right).

        If `track_nonshared_side` is `"right"` (for C->N) or `"left"` (for N->C),
        also returns exact unnormalized log-mass per nonshared state `(|N|,)`.
        """
        B = prefix.shape[0] - 1
        K = B - 1
        p = prefix[1:B]
        q = suffix[1:B]

        lse_pL_all = _lse(p[:, Z_left, :], axis=1)
        lse_qR_all = _lse(q[:, Z_right, :], axis=1)

        b_terms: list[np.ndarray] = []
        s_terms: list[np.ndarray] = []
        lt_terms: list[float] = []
        eq_terms: list[float] = []
        gt_terms: list[float] = []
        valid_count = 0

        zN_terms: list[np.ndarray] = []
        nN = len(self.N)

        for r in range(self.k_phased):
            ZLa = Z_left_asym[r]
            ZRa = Z_right_asym[r]
            flip = np.arange(self.n_phi) ^ (1 << r)
            nLa, nRa = len(ZLa), len(ZRa)
            nL, nR = len(Z_left), len(Z_right)

            # Subcase 1: s < b (switch strictly in left region; z_L in ZLa, z_R in Z_right)
            if K >= 2 and nLa > 0 and nR > 0:
                valid_count += self.n_phi * (K * (K - 1) // 2) * nLa * nR
                pLa = p[:, ZLa, :]
                pLa_f = pLa[:, :, flip]
                D_L = pLa - pLa_f
                P_L = np.full_like(D_L, -np.inf)
                P_L[1:] = _acc_lse(D_L[:-1], axis=0)
                left_comb = pLa_f + P_L  # (K, nLa, n_phi)
                lse_left_comb = _lse(left_comb, axis=1)  # (K, n_phi)
                b_lt = lse_left_comb + lse_qR_all[:, flip]
                b_terms.append(_lse(b_lt, axis=1))
                lt_terms.append(float(_lse(b_lt.ravel())))

                B_tail = pLa_f + lse_qR_all[:, None, flip]
                R_tail = np.full_like(B_tail, -np.inf)
                R_tail[:-1] = _acc_lse(B_tail[1:][::-1], axis=0)[::-1]
                s_lt = _lse(D_L + R_tail, axis=1)
                s_terms.append(_lse(s_lt, axis=1))

                if track_nonshared_side == "right":
                    # Z_right is N; aggregate exact log-mass per z_R in N.
                    per_z = _lse(lse_left_comb[:, None, :] + q[:, Z_right, :][:, :, flip], axis=(0, 2))
                    zN_terms.append(per_z)
                elif track_nonshared_side == "left":
                    # Z_left is N; ZLa is subset of N.
                    per_sub = _lse(left_comb + lse_qR_all[:, None, flip], axis=(0, 2))
                    vec = np.full(nN, -np.inf, dtype=np.float64)
                    vec[self._n_pos[ZLa]] = per_sub
                    zN_terms.append(vec)

            # Subcase 2: s == b (coincident; requires BOTH z_L in ZLa and z_R in ZRa)
            if K >= 1 and nLa > 0 and nRa > 0:
                valid_count += self.n_phi * K * nLa * nRa
                lse_pLa = _lse(p[:, ZLa, :], axis=1)
                lse_qRa_f = _lse(q[:, ZRa, :][:, :, flip], axis=1)
                bs_eq = lse_pLa + lse_qRa_f
                vec_eq = _lse(bs_eq, axis=1)
                b_terms.append(vec_eq)
                s_terms.append(vec_eq)
                eq_terms.append(float(_lse(vec_eq)))

                if track_nonshared_side == "right":
                    per_sub = _lse(lse_pLa[:, None, :] + q[:, ZRa, :][:, :, flip], axis=(0, 2))
                    vec = np.full(nN, -np.inf, dtype=np.float64)
                    vec[self._n_pos[ZRa]] = per_sub
                    zN_terms.append(vec)
                elif track_nonshared_side == "left":
                    per_sub = _lse(p[:, ZLa, :] + lse_qRa_f[:, None, :], axis=(0, 2))
                    vec = np.full(nN, -np.inf, dtype=np.float64)
                    vec[self._n_pos[ZLa]] = per_sub
                    zN_terms.append(vec)

            # Subcase 3: s > b (switch strictly in right region; z_L in Z_left, z_R in ZRa)
            if K >= 2 and nL > 0 and nRa > 0:
                valid_count += self.n_phi * (K * (K - 1) // 2) * nL * nRa
                pRa = p[:, ZRa, :]
                qRa_f = q[:, ZRa, :][:, :, flip]
                D_R = pRa + qRa_f
                Q_R = np.full_like(D_R, -np.inf)
                Q_R[:-1] = _acc_lse(D_R[1:][::-1], axis=0)[::-1]
                right_comb = Q_R - pRa  # (K, nRa, n_phi)
                lse_right_comb = _lse(right_comb, axis=1)  # (K, n_phi)
                b_gt = lse_pL_all + lse_right_comb
                b_terms.append(_lse(b_gt, axis=1))
                gt_terms.append(float(_lse(b_gt.ravel())))

                B_head = lse_pL_all[:, None, :] - pRa
                L_head = np.full_like(B_head, -np.inf)
                L_head[1:] = _acc_lse(B_head[:-1], axis=0)
                s_gt = _lse(D_R + L_head, axis=1)
                s_terms.append(_lse(s_gt, axis=1))

                if track_nonshared_side == "right":
                    per_sub = _lse(lse_pL_all[:, None, :] + right_comb, axis=(0, 2))
                    vec = np.full(nN, -np.inf, dtype=np.float64)
                    vec[self._n_pos[ZRa]] = per_sub
                    zN_terms.append(vec)
                elif track_nonshared_side == "left":
                    per_z = _lse(p[:, Z_left, :] + lse_right_comb[:, None, :], axis=(0, 2))
                    zN_terms.append(per_z)

        def _combine_vecs(vecs: list[np.ndarray], length: int) -> np.ndarray:
            if not vecs:
                return np.full(length, -np.inf, dtype=np.float64)
            return _lse(np.stack(vecs, axis=0), axis=0)

        log_b = _combine_vecs(b_terms, K)
        log_s = _combine_vecs(s_terms, K)
        orders = dict(
            s_lt_b=float(_lse(lt_terms)) if lt_terms else -np.inf,
            s_eq_b=float(_lse(eq_terms)) if eq_terms else -np.inf,
            s_gt_b=float(_lse(gt_terms)) if gt_terms else -np.inf,
        )
        log_zN = _combine_vecs(zN_terms, nN) if track_nonshared_side is not None else None
        return log_b, log_s, orders, valid_count, log_zN

    def sumprod(
        self,
        E_view: np.ndarray,
        span_cm: float,
        tau: float = 1.0,
        class_priors: Sequence[float] | np.ndarray | None = None,
        need_per_bin: bool = False,
        min_orientable: float = 0.5,
    ) -> dict[str, object]:
        """Exact cutpoint-marginalized inference over the 5 competing hypotheses."""
        L = np.asarray(E_view, dtype=np.float64) * float(tau)
        B = L.shape[0]
        if B < 2:
            raise ValueError(f"sumprod requires at least 2 bins, got {B}")
        K = B - 1
        edges_cm = (np.arange(1, B, dtype=np.float64) / B) * float(span_cm)
        prefix, suffix, total = self._prefixes(L)
        p = prefix[1:B]
        q = suffix[1:B]

        # M0: continuous (z in C, constant phi)
        tot_C = total[self.C, :]
        m0_norm = math.log(len(self.C) * self.n_phi)
        ll_cont = float(_lse(tot_C.ravel()) - m0_norm)

        # M1: phase_error (z in C_asym[r], 1 phase switch at s)
        m1_s_vecs: list[np.ndarray] = []
        m1_count = 0
        for r in range(self.k_phased):
            Ca = self.C_asym[r]
            if len(Ca) == 0:
                continue
            flip = np.arange(self.n_phi) ^ (1 << r)
            m1_count += len(Ca) * self.n_phi * K
            sc = p[:, Ca, :] + q[:, Ca, :][:, :, flip]
            m1_s_vecs.append(_lse(sc.reshape(K, -1), axis=1))
        if m1_count > 0:
            m1_log_s = _lse(np.stack(m1_s_vecs, axis=0), axis=0)
            ll_phase = float(_lse(m1_log_s) - math.log(m1_count))
            p_s_phase = np.exp(m1_log_s - _lse(m1_log_s))
        else:
            ll_phase = -np.inf
            p_s_phase = np.zeros(K, dtype=np.float64)

        # M2: genuine_boundary (1 C <-> N boundary at b, constant phi)
        lse_pC = _lse(p[:, self.C, :], axis=1)
        lse_pN = _lse(p[:, self.N, :], axis=1)
        lse_qC = _lse(q[:, self.C, :], axis=1)
        lse_qN = _lse(q[:, self.N, :], axis=1)
        m2_left_b = _lse(lse_pC + lse_qN, axis=1)
        m2_right_b = _lse(lse_pN + lse_qC, axis=1)
        m2_count = 2 * K * self.n_phi * len(self.C) * len(self.N)
        m2_total_b = np.logaddexp(m2_left_b, m2_right_b)
        m2_z = float(_lse(m2_total_b))
        ll_bound = float(m2_z - math.log(m2_count))
        p_b_bound = np.exp(m2_total_b - m2_z)
        p_left_bound = float(np.exp(_lse(m2_left_b) - m2_z))

        # Exact nonshared-side state posterior under M2
        m2_zN_left = _lse(lse_pC[:, None, :] + q[:, self.N, :], axis=(0, 2))
        m2_zN_right = _lse(p[:, self.N, :] + lse_qC[:, None, :], axis=(0, 2))
        m2_log_zN = np.logaddexp(m2_zN_left, m2_zN_right)
        p_zN_m2 = np.exp(m2_log_zN - m2_z)

        # M3: combined (1 C <-> N boundary at b AND 1 identifiable phase switch at s)
        lb_L, ls_L, ord_L, cnt_L, zN_L = self._combined_dir_sumprod(
            prefix, suffix, self.C, self.N, self.C_asym, self.N_asym, track_nonshared_side="right"
        )
        lb_R, ls_R, ord_R, cnt_R, zN_R = self._combined_dir_sumprod(
            prefix, suffix, self.N, self.C, self.N_asym, self.C_asym, track_nonshared_side="left"
        )
        m3_total_b = np.logaddexp(lb_L, lb_R)
        m3_total_s = np.logaddexp(ls_L, ls_R)
        m3_count = cnt_L + cnt_R
        m3_z = float(_lse(m3_total_b))
        ll_comb = float(m3_z - math.log(m3_count)) if (m3_count > 0 and np.isfinite(m3_z)) else -np.inf
        p_b_comb = np.exp(m3_total_b - m3_z) if np.isfinite(m3_z) else np.zeros(K, dtype=np.float64)
        p_s_comb = np.exp(m3_total_s - _lse(m3_total_s)) if np.isfinite(m3_z) else np.zeros(K, dtype=np.float64)
        p_left_comb = float(np.exp(_lse(lb_L) - m3_z)) if np.isfinite(m3_z) else 0.5
        ord_comb = {
            k: float(np.exp(np.logaddexp(ord_L[k], ord_R[k]) - m3_z)) if np.isfinite(m3_z) else 0.0
            for k in ("s_lt_b", "s_eq_b", "s_gt_b")
        }
        if np.isfinite(m3_z) and zN_L is not None and zN_R is not None:
            p_zN_m3 = np.exp(np.logaddexp(zN_L, zN_R) - m3_z)
        else:
            p_zN_m3 = np.zeros(len(self.N), dtype=np.float64)

        # M4: background_subgroup (4 equally weighted submodels strictly within N)
        tot_N = total[self.N, :]
        ll_bg_00 = float(_lse(tot_N.ravel()) - math.log(len(self.N) * self.n_phi))
        m4_01_vecs: list[float] = []
        m4_01_cnt = 0
        for r in range(self.k_phased):
            Na = self.N_asym[r]
            if len(Na) == 0:
                continue
            flip = np.arange(self.n_phi) ^ (1 << r)
            m4_01_cnt += len(Na) * self.n_phi * K
            sc = p[:, Na, :] + q[:, Na, :][:, :, flip]
            m4_01_vecs.append(float(_lse(sc.ravel())))
        ll_bg_01 = float(_lse(m4_01_vecs) - math.log(m4_01_cnt)) if m4_01_cnt else -np.inf
        ll_bg_10 = float(
            _lse((lse_pN + lse_qN).ravel()) - math.log(K * self.n_phi * len(self.N) * len(self.N))
        )
        lb_NN, _, _, cnt_NN, _ = self._combined_dir_sumprod(
            prefix, suffix, self.N, self.N, self.N_asym, self.N_asym
        )
        ll_bg_11 = float(_lse(lb_NN) - math.log(cnt_NN)) if cnt_NN else -np.inf
        bg_parts = [x for x in (ll_bg_00, ll_bg_01, ll_bg_10, ll_bg_11) if np.isfinite(x)]
        ll_bg = float(_lse(bg_parts) - math.log(len(bg_parts)))

        lls = np.array([ll_cont, ll_phase, ll_bound, ll_comb, ll_bg], dtype=np.float64)
        priors = (
            np.full(5, 0.2, dtype=np.float64)
            if class_priors is None
            else np.asarray(class_priors, dtype=np.float64)
        )
        if priors.shape != (5,) or not np.all(np.isfinite(priors)) or np.any(priors <= 0.0):
            raise ValueError("class_priors must be 5 strictly positive finite weights")
        priors = priors / priors.sum()
        log_post_unnorm = lls + np.log(priors)
        log_z = float(_lse(log_post_unnorm))
        post = np.exp(log_post_unnorm - log_z)

        log_full = float(_lse(log_post_unnorm[:2]))
        log_nonfull = float(_lse(log_post_unnorm[2:]))
        full_margin = float(log_full - log_nonfull)

        w_b = float(post[2] + post[3])
        if w_b > 1e-15:
            p_b_any = (post[2] * p_b_bound + post[3] * p_b_comb) / w_b
            p_left_any = float((post[2] * p_left_bound + post[3] * p_left_comb) / w_b)
            p_zN_any = (post[2] * p_zN_m2 + post[3] * p_zN_m3) / w_b
        else:
            p_b_any = p_b_bound
            p_left_any = p_left_bound
            p_zN_any = p_zN_m2

        w_s = float(post[1] + post[3])
        p_s_any = (post[1] * p_s_phase + post[3] * p_s_comb) / w_s if w_s > 1e-15 else p_s_phase

        out: dict[str, object] = dict(
            lls=dict(zip(HYPOTHESES, [float(v) for v in lls])),
            post=dict(zip(HYPOTHESES, [float(v) for v in post])),
            map_class=HYPOTHESES[int(np.argmax(post))],
            map_prob=float(np.max(post)),
            full_margin=full_margin,
            p_left_bound=p_left_bound,
            p_left_comb=p_left_comb,
            p_left_any=p_left_any,
            ord_comb=ord_comb,
            p_b_bound=p_b_bound,
            p_b_comb=p_b_comb,
            p_b_any=p_b_any,
            p_s_phase=p_s_phase,
            p_s_comb=p_s_comb,
            p_s_any=p_s_any,
            b_bound=credible_interval(p_b_bound, edges_cm),
            b_comb=credible_interval(p_b_comb, edges_cm),
            b_any=credible_interval(p_b_any, edges_cm),
            s_phase=credible_interval(p_s_phase, edges_cm),
            s_comb=credible_interval(p_s_comb, edges_cm),
            s_any=credible_interval(p_s_any, edges_cm),
            nonshared_phased_dropout_prob=float(np.clip(p_zN_any[self.n_is_phased_dropout].sum(), 0.0, 1.0)),
            nonshared_unorientable_prob=float(np.clip(p_zN_any[self.n_is_unorientable_p0].sum(), 0.0, 1.0)),
            nonshared_opposite_bridge_prob=float(np.clip(p_zN_any[self.n_is_opposite_bridge].sum(), 0.0, 1.0)),
            bg_sub=dict(static=ll_bg_00, static_sw=ll_bg_01, change=ll_bg_10, change_sw=ll_bg_11),
            bin_common=self._bin_common_prob(B, post, m2_left_b, m2_right_b, m2_z, lb_L, lb_R, m3_z),
        )
        if need_per_bin:
            bin_orientable, bin_col0_cond, bin_col0 = self._bin_orientation_prob(
                L, prefix, suffix, total, post, lls, m1_count, m2_count, m3_count, min_orientable=min_orientable
            )
            out["bin_orientable"] = bin_orientable
            out["bin_col0_conditional"] = bin_col0_cond
            out["bin_col0"] = bin_col0
        return out

    def _bin_common_prob(
        self,
        B: int,
        post: np.ndarray,
        m2_l: np.ndarray,
        m2_r: np.ndarray,
        m2_z: float,
        m3_l: np.ndarray,
        m3_r: np.ndarray,
        m3_z: float,
    ) -> np.ndarray:
        prob = np.full(B, float(post[0] + post[1]), dtype=np.float64)
        for w, ll_l, ll_r, lz in ((post[2], m2_l, m2_r, m2_z), (post[3], m3_l, m3_r, m3_z)):
            if w <= 1e-15 or not np.isfinite(lz):
                continue
            pl = np.exp(ll_l - lz)
            pr = np.exp(ll_r - lz)
            left_cov = np.r_[np.cumsum(pl[::-1])[::-1], 0.0]
            right_cov = np.r_[0.0, np.cumsum(pr)]
            prob += float(w) * (left_cov + right_cov)
        return np.clip(prob, 0.0, 1.0)

    def _bin_orientation_prob(
        self,
        L: np.ndarray,
        prefix: np.ndarray,
        suffix: np.ndarray,
        total: np.ndarray,
        post: np.ndarray,
        lls: np.ndarray,
        m1_cnt: int,
        m2_cnt: int,
        m3_cnt: int,
        *,
        min_orientable: float = 0.5,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Exact per-bin orientable mass `P(z_t in C_asym[0] | Y)` and focal copy probability.

        Returns `(bin_orientable, bin_col0_conditional, bin_col0)` where `bin_col0`
        is `NaN` wherever `bin_orientable < min_orientable` (never silently 0.5).
        """
        B = L.shape[0]
        K = B - 1
        p = prefix[1:B]
        q = suffix[1:B]
        C0 = self.C_asym[0]
        if len(C0) == 0:
            zeros = np.zeros(B, dtype=np.float64)
            nans = np.full(B, np.nan, dtype=np.float64)
            return zeros, nans, nans.copy()

        col0_is_A = np.zeros((len(C0), self.n_phi), dtype=bool)
        for iz, z in enumerate(C0):
            cs = self.common_side[z, 0]
            for phi in range(self.n_phi):
                col0_is_A[iz, phi] = (cs ^ (phi & 1)) == 0

        num = np.zeros(B, dtype=np.float64)
        den = np.zeros(B, dtype=np.float64)

        # M0: continuous
        if post[0] > 1e-12:
            w0 = np.exp(total[C0, :] - _lse(total[self.C, :].ravel()))
            num += post[0] * float(w0[col0_is_A].sum())
            den += post[0] * float(w0.sum())

        # M1: phase_error
        if post[1] > 1e-12 and m1_cnt > 0:
            lz1 = lls[1] + math.log(m1_cnt)
            for r in range(self.k_phased):
                Ca = self.C_asym[r]
                if len(Ca) == 0:
                    continue
                flip = np.arange(self.n_phi) ^ (1 << r)
                mask_c0 = self.asym[Ca, 0]
                if not np.any(mask_c0):
                    continue
                Ca0 = Ca[mask_c0]
                c0_flag = np.array(
                    [[(self.common_side[z, 0] ^ (phi & 1)) == 0 for phi in range(self.n_phi)] for z in Ca0]
                )
                c0_flag_f = c0_flag[:, flip]
                sc = np.exp(p[:, Ca0, :] + q[:, Ca0, :][:, :, flip] - lz1)
                pre_a = (sc * c0_flag[None, :, :]).sum(axis=(1, 2))
                post_a = (sc * c0_flag_f[None, :, :]).sum(axis=(1, 2))
                tot_s = sc.sum(axis=(1, 2))
                num += post[1] * (np.r_[np.cumsum(pre_a[::-1])[::-1], 0.0] + np.r_[0.0, np.cumsum(post_a)])
                den += post[1] * float(tot_s.sum())

        # M2: genuine_boundary
        if post[2] > 1e-12:
            lz2 = lls[2] + math.log(m2_cnt)
            lse_pN = _lse(p[:, self.N, :], axis=1)
            lse_qN = _lse(q[:, self.N, :], axis=1)
            wL = np.exp(p[:, C0, :] + lse_qN[:, None, :] - lz2)
            aL = (wL * col0_is_A[None, :, :]).sum(axis=(1, 2))
            dL = wL.sum(axis=(1, 2))
            num += post[2] * np.r_[np.cumsum(aL[::-1])[::-1], 0.0]
            den += post[2] * np.r_[np.cumsum(dL[::-1])[::-1], 0.0]

            wR = np.exp(lse_pN[:, None, :] + q[:, C0, :] - lz2)
            aR = (wR * col0_is_A[None, :, :]).sum(axis=(1, 2))
            dR = wR.sum(axis=(1, 2))
            num += post[2] * np.r_[0.0, np.cumsum(aR)]
            den += post[2] * np.r_[0.0, np.cumsum(dR)]

        # M3: combined
        if post[3] > 1e-12 and m3_cnt > 0:
            lz3 = lls[3] + math.log(m3_cnt)
            lse_pN = _lse(p[:, self.N, :], axis=1)
            lse_qN = _lse(q[:, self.N, :], axis=1)
            for r in range(self.k_phased):
                flip = np.arange(self.n_phi) ^ (1 << r)
                Ca = self.C_asym[r]
                Na = self.N_asym[r]
                Ca0 = Ca[self.asym[Ca, 0]]

                # Left boundary (z_L in C, z_R in N): bin t is common iff b > t
                if K >= 2 and len(Ca0) > 0:
                    c0_pre = np.array(
                        [[(self.common_side[z, 0] ^ (phi & 1)) == 0 for phi in range(self.n_phi)] for z in Ca0]
                    )
                    c0_post = c0_pre[:, flip]
                    pLa = p[:, Ca0, :]
                    pLa_f = pLa[:, :, flip]
                    D_L = pLa - pLa_f
                    B_tail = pLa_f + lse_qN[:, None, flip]
                    R_tail = np.full_like(B_tail, -np.inf)
                    R_tail[:-1] = _acc_lse(B_tail[1:][::-1], axis=0)[::-1]
                    w_pre_s = np.exp(D_L + R_tail - lz3)
                    pre_a_s = (w_pre_s * c0_pre[None, :, :]).sum(axis=(1, 2))
                    pre_d_s = w_pre_s.sum(axis=(1, 2))
                    num += post[3] * np.r_[np.cumsum(pre_a_s[::-1])[::-1], 0.0]
                    den += post[3] * np.r_[np.cumsum(pre_d_s[::-1])[::-1], 0.0]

                    P_le = _acc_lse(D_L, axis=0)
                    Q_gt = _acc_lse(B_tail[::-1], axis=0)[::-1]
                    if B >= 3:
                        w_mid = np.exp(P_le[:-1] + Q_gt[1:] - lz3)
                        num[1:-1] += post[3] * (w_mid * c0_post[None, :, :]).sum(axis=(1, 2))
                        den[1:-1] += post[3] * w_mid.sum(axis=(1, 2))

                if len(Ca0) > 0 and len(Na) > 0:
                    c0_pre = np.array(
                        [[(self.common_side[z, 0] ^ (phi & 1)) == 0 for phi in range(self.n_phi)] for z in Ca0]
                    )
                    lse_qRa_f = _lse(q[:, Na, :][:, :, flip], axis=1)
                    w_eq = np.exp(p[:, Ca0, :] + lse_qRa_f[:, None, :] - lz3)
                    num += post[3] * np.r_[np.cumsum((w_eq * c0_pre[None, :, :]).sum(axis=(1, 2))[::-1])[::-1], 0.0]
                    den += post[3] * np.r_[np.cumsum(w_eq.sum(axis=(1, 2))[::-1])[::-1], 0.0]

                if K >= 2 and len(C0) > 0 and len(Na) > 0:
                    pRa = p[:, Na, :]
                    D_R = pRa + q[:, Na, :][:, :, flip]
                    Q_R = np.full_like(D_R, -np.inf)
                    Q_R[:-1] = _acc_lse(D_R[1:][::-1], axis=0)[::-1]
                    right_sum = _lse(Q_R - pRa, axis=1)
                    w_gt = np.exp(p[:, C0, :] + right_sum[:, None, :] - lz3)
                    num += post[3] * np.r_[np.cumsum((w_gt * col0_is_A[None, :, :]).sum(axis=(1, 2))[::-1])[::-1], 0.0]
                    den += post[3] * np.r_[np.cumsum(w_gt.sum(axis=(1, 2))[::-1])[::-1], 0.0]

                # Right boundary (z_L in N, z_R in C): bin t is common iff b <= t
                if K >= 2 and len(Na) > 0 and len(C0) > 0:
                    pNa = p[:, Na, :]
                    D_L = pNa - pNa[:, :, flip]
                    P_L = np.full_like(D_L, -np.inf)
                    P_L[1:] = _acc_lse(D_L[:-1], axis=0)
                    left_sum = _lse(pNa[:, :, flip] + P_L, axis=1)
                    c0_post = col0_is_A[:, flip]
                    w_lt = np.exp(left_sum[:, None, :] + q[:, C0, :][:, :, flip] - lz3)
                    num += post[3] * np.r_[0.0, np.cumsum((w_lt * c0_post[None, :, :]).sum(axis=(1, 2)))]
                    den += post[3] * np.r_[0.0, np.cumsum(w_lt.sum(axis=(1, 2)))]

                if len(Ca0) > 0 and len(Na) > 0:
                    c0_post = np.array(
                        [[(self.common_side[z, 0] ^ (phi & 1)) == 0 for phi in range(self.n_phi)] for z in Ca0]
                    )[:, flip]
                    lse_pNa = _lse(p[:, Na, :], axis=1)
                    w_eq = np.exp(lse_pNa[:, None, :] + q[:, Ca0, :][:, :, flip] - lz3)
                    num += post[3] * np.r_[0.0, np.cumsum((w_eq * c0_post[None, :, :]).sum(axis=(1, 2)))]
                    den += post[3] * np.r_[0.0, np.cumsum(w_eq.sum(axis=(1, 2)))]

                if K >= 2 and len(Ca0) > 0:
                    c0_pre = np.array(
                        [[(self.common_side[z, 0] ^ (phi & 1)) == 0 for phi in range(self.n_phi)] for z in Ca0]
                    )
                    c0_post = c0_pre[:, flip]
                    pRa = p[:, Ca0, :]
                    qRa_f = q[:, Ca0, :][:, :, flip]
                    D_R = pRa + qRa_f
                    B_head = lse_pN[:, None, :] - pRa
                    L_head = np.full_like(B_head, -np.inf)
                    L_head[1:] = _acc_lse(B_head[:-1], axis=0)
                    w_post_s = np.exp(D_R + L_head - lz3)
                    num += post[3] * np.r_[0.0, np.cumsum((w_post_s * c0_post[None, :, :]).sum(axis=(1, 2)))]
                    den += post[3] * np.r_[0.0, np.cumsum(w_post_s.sum(axis=(1, 2)))]
                    if B >= 3:
                        H_le = _acc_lse(B_head, axis=0)
                        T_gt = _acc_lse(D_R[::-1], axis=0)[::-1]
                        w_mid = np.exp(H_le[:-1] + T_gt[1:] - lz3)
                        num[1:-1] += post[3] * (w_mid * c0_pre[None, :, :]).sum(axis=(1, 2))
                        den[1:-1] += post[3] * w_mid.sum(axis=(1, 2))

        bin_orientable = np.clip(den, 0.0, 1.0)
        safe_den = np.where(den > 1e-15, den, 1.0)
        bin_col0_cond = np.where(den > 1e-15, np.clip(num / safe_den, 0.0, 1.0), np.nan)
        gate = max(float(min_orientable), 1e-15)
        bin_col0 = np.where(bin_orientable >= gate, bin_col0_cond, np.nan)
        return bin_orientable, bin_col0_cond, bin_col0

    # ------------------------------------------------------------------
    # Exact O(B * S) Full Unconstrained Rank-2 Factorial HMM
    # ------------------------------------------------------------------
    def _fhmm_forward_batch(self, L: np.ndarray, qz: float, qp: float) -> tuple[np.ndarray, np.ndarray]:
        """Batched log-space forward pass for all 6 inclusion-exclusion subsets in O(B * S)."""
        B = L.shape[0]
        nC, nN = len(self.C), len(self.N)
        allow_C = np.array([True, False, True, True, True, False])
        allow_N = np.array([True, True, False, False, True, True])
        allow_jump = np.array([True, True, False, False, True, True])
        allow_flip = np.array([True, True, False, True, False, False])

        log_init = np.full((6, self.n_states, self.n_phi), -np.inf, dtype=np.float64)
        log_init[np.ix_(np.flatnonzero(allow_C), self.C)] = -math.log(2.0 * nC * self.n_phi)
        log_init[np.ix_(np.flatnonzero(allow_N), self.N)] = -math.log(2.0 * nN * self.n_phi)

        l_stay_p = math.log(1.0 - qp)
        l_flip_p = math.log(qp) if qp > 0.0 else -np.inf
        l_stay_z = math.log(1.0 - qz)
        l_c2n = math.log(qz / nN) if qz > 0.0 else -np.inf
        l_n2c = math.log((0.5 * qz) / nC) if qz > 0.0 else -np.inf
        l_n2n = math.log((0.5 * qz) / nN) if qz > 0.0 else -np.inf

        flip_mask = allow_flip[:, None, None]
        jump_cn = (allow_C & allow_N & allow_jump)[:, None, None]
        jump_nn = (allow_N & allow_jump)[:, None, None]
        mask_C = allow_C[:, None, None]
        mask_N = allow_N[:, None, None]
        flips = [np.arange(self.n_phi) ^ (1 << r) for r in range(self.k_phased)]

        alpha0 = np.empty((B, self.n_states, self.n_phi), dtype=np.float64)
        cur = log_init + L[0][None, :, :]
        alpha0[0] = cur[0]

        for t in range(1, B):
            phi_cur = cur
            for flip in flips:
                stay = phi_cur + l_stay_p
                if np.isfinite(l_flip_p):
                    sw = phi_cur[:, :, flip] + l_flip_p
                    phi_cur = np.where(flip_mask, np.logaddexp(stay, sw), stay)
                else:
                    phi_cur = stay

            sum_C = _lse(phi_cur[:, self.C, :], axis=1)
            sum_N = _lse(phi_cur[:, self.N, :], axis=1)

            nxt = np.full_like(phi_cur, -np.inf)
            c_part = phi_cur[:, self.C, :] + l_stay_z
            if np.isfinite(l_n2c):
                c_part = np.where(jump_cn, np.logaddexp(c_part, sum_N[:, None, :] + l_n2c), c_part)
            nxt[:, self.C, :] = np.where(mask_C, c_part, -np.inf)

            n_part = phi_cur[:, self.N, :] + l_stay_z
            if np.isfinite(l_c2n):
                n_part = np.where(jump_cn, np.logaddexp(n_part, sum_C[:, None, :] + l_c2n), n_part)
            if np.isfinite(l_n2n):
                n_part = np.where(jump_nn, np.logaddexp(n_part, sum_N[:, None, :] + l_n2n), n_part)
            nxt[:, self.N, :] = np.where(mask_N, n_part, -np.inf)

            cur = nxt + L[t][None, :, :]
            alpha0[t] = cur[0]

        totals = _lse(cur.reshape(6, -1), axis=1)
        return alpha0, totals

    def _fhmm_backward(self, L: np.ndarray, qz: float, qp: float) -> np.ndarray:
        """Full unconstrained log-space backward pass in O(B * S)."""
        B = L.shape[0]
        nC, nN = len(self.C), len(self.N)
        l_stay_p = math.log(1.0 - qp)
        l_flip_p = math.log(qp) if qp > 0.0 else -np.inf
        l_stay_z = math.log(1.0 - qz)
        l_c2n = math.log(qz / nN) if qz > 0.0 else -np.inf
        l_n2c = math.log((0.5 * qz) / nC) if qz > 0.0 else -np.inf
        l_n2n = math.log((0.5 * qz) / nN) if qz > 0.0 else -np.inf

        beta = np.zeros((B, self.n_states, self.n_phi), dtype=np.float64)
        for t in range(B - 2, -1, -1):
            nxt = beta[t + 1] + L[t + 1]
            sum_C = _lse(nxt[self.C, :], axis=0)
            sum_N = _lse(nxt[self.N, :], axis=0)
            after_z = np.empty_like(nxt)
            after_z[self.C, :] = np.logaddexp(nxt[self.C, :] + l_stay_z, sum_N[None, :] + l_c2n)
            after_z[self.N, :] = np.logaddexp(
                np.logaddexp(nxt[self.N, :] + l_stay_z, sum_C[None, :] + l_n2c),
                sum_N[None, :] + l_n2n,
            )
            cur = after_z
            for r in range(self.k_phased):
                if np.isfinite(l_flip_p):
                    flip = np.arange(self.n_phi) ^ (1 << r)
                    cur = np.logaddexp(cur + l_stay_p, cur[:, flip] + l_flip_p)
                else:
                    cur = cur + l_stay_p
            beta[t] = cur
        return beta

    def _fhmm_two_slice_switch(
        self,
        a_phi_cond: np.ndarray,
        b_nxt: np.ndarray,
        asym_mask: np.ndarray,
        log_full: float,
        l_stay_z: float,
        l_c2n: float,
        l_n2c: float,
        l_n2n: float,
    ) -> np.ndarray:
        """Exact two-slice switch probability for a given phase-flip slice and asymmetry mask."""
        K = a_phi_cond.shape[0]
        if not np.any(asym_mask):
            return np.zeros(K, dtype=np.float64)
        terms = []
        same = _lse((a_phi_cond[:, asym_mask, :] + l_stay_z + b_nxt[:, asym_mask, :]).reshape(K, -1), axis=1)
        terms.append(same)
        c_a = np.flatnonzero(self.is_common & asym_mask)
        n_a = np.flatnonzero((~self.is_common) & asym_mask)
        if len(c_a) and len(n_a):
            if np.isfinite(l_c2n):
                terms.append(
                    _lse(_lse(a_phi_cond[:, c_a, :], axis=1) + _lse(b_nxt[:, n_a, :], axis=1) + l_c2n, axis=1)
                )
            if np.isfinite(l_n2c):
                terms.append(
                    _lse(_lse(a_phi_cond[:, n_a, :], axis=1) + _lse(b_nxt[:, c_a, :], axis=1) + l_n2c, axis=1)
                )
        if len(n_a) and np.isfinite(l_n2n):
            terms.append(
                _lse(_lse(a_phi_cond[:, n_a, :], axis=1) + _lse(b_nxt[:, n_a, :], axis=1) + l_n2n, axis=1)
            )
        log_p = _lse(np.stack(terms, axis=0), axis=0) - log_full
        return np.clip(np.exp(log_p), 0.0, 1.0)

    def fhmm(
        self,
        E_view: np.ndarray,
        span_cm: float,
        rho_z: float = 0.04,
        rho_phi: float = 0.04,
        tau: float = 1.0,
        min_orientable: float = 0.5,
    ) -> dict[str, object]:
        """Full unconstrained Factorial HMM inference in O(B * S)."""
        L = np.asarray(E_view, dtype=np.float64) * float(tau)
        B = L.shape[0]
        if B < 2:
            raise ValueError(f"fhmm requires at least 2 bins, got {B}")
        if rho_z < 0.0 or rho_phi < 0.0 or not (np.isfinite(rho_z) and np.isfinite(rho_phi)):
            raise ValueError("rho_z and rho_phi must be finite and nonnegative")

        dt = float(span_cm) / B
        qz = 1.0 - math.exp(-float(rho_z) * dt)
        qp = 1.0 - math.exp(-float(rho_phi) * dt)
        edges_cm = (np.arange(1, B, dtype=np.float64) / B) * float(span_cm)

        alpha, totals = self._fhmm_forward_batch(L, qz, qp)
        log_full, log_bg, log_c_noflip, log_c_flip, log_noflip, log_bg_noflip = [float(x) for x in totals]

        m_cont = log_c_noflip
        m_phase = _logsubexp(log_c_flip, log_c_noflip)
        m_bound = _logsubexp(log_noflip, np.logaddexp(log_c_noflip, log_bg_noflip))
        m_bg = log_bg
        known_other = float(_lse(np.array([m_cont, m_phase, m_bound, m_bg], dtype=np.float64)))
        m_comb = _logsubexp(log_full, known_other)

        masses = np.array([m_cont, m_phase, m_bound, m_comb, m_bg], dtype=np.float64)
        post = np.exp(masses - float(_lse(masses)))
        full_margin = float(_lse(masses[:2]) - _lse(masses[2:]))

        beta = self._fhmm_backward(L, qz, qp)
        gamma = np.exp(alpha + beta - log_full)
        bin_common = np.clip(gamma[:, self.C, :].sum(axis=(1, 2)), 0.0, 1.0)

        C0 = self.C_asym[0]
        if len(C0) > 0:
            col0_is_A = np.array(
                [[(self.common_side[z, 0] ^ (phi & 1)) == 0 for phi in range(self.n_phi)] for z in C0]
            )
            g_c0 = gamma[:, C0, :]
            den = g_c0.sum(axis=(1, 2))
            num = (g_c0 * col0_is_A[None, :, :]).sum(axis=(1, 2))
            bin_orientable = np.clip(den, 0.0, 1.0)
            safe_den = np.where(den > 1e-15, den, 1.0)
            bin_col0_cond = np.where(den > 1e-15, np.clip(num / safe_den, 0.0, 1.0), np.nan)
            gate = max(float(min_orientable), 1e-15)
            bin_col0 = np.where(bin_orientable >= gate, bin_col0_cond, np.nan)
        else:
            bin_orientable = np.zeros(B, dtype=np.float64)
            bin_col0_cond = np.full(B, np.nan, dtype=np.float64)
            bin_col0 = np.full(B, np.nan, dtype=np.float64)

        l_stay_p = math.log(1.0 - qp)
        l_flip_p = math.log(qp) if qp > 0.0 else -np.inf
        l_stay_z = math.log(1.0 - qz)
        l_c2n = math.log(qz / len(self.N)) if qz > 0.0 else -np.inf
        l_n2c = math.log((0.5 * qz) / len(self.C)) if qz > 0.0 else -np.inf
        l_n2n = math.log((0.5 * qz) / len(self.N)) if qz > 0.0 else -np.inf

        a_t = alpha[:-1]
        b_nxt = beta[1:] + L[1:]
        a_phi = a_t
        for r in range(self.k_phased):
            if np.isfinite(l_flip_p):
                flip = np.arange(self.n_phi) ^ (1 << r)
                a_phi = np.logaddexp(a_phi + l_stay_p, a_phi[:, :, flip] + l_flip_p)
            else:
                a_phi = a_phi + l_stay_p

        if np.isfinite(l_c2n):
            c2n = _lse(_lse(a_phi[:, self.C, :], axis=1) + _lse(b_nxt[:, self.N, :], axis=1) + l_c2n, axis=1)
            n2c = _lse(_lse(a_phi[:, self.N, :], axis=1) + _lse(b_nxt[:, self.C, :], axis=1) + l_n2c, axis=1)
            p_b_cut = np.clip(np.exp(np.logaddexp(c2n, n2c) - log_full), 0.0, 1.0)
        else:
            p_b_cut = np.zeros(B - 1, dtype=np.float64)

        # Per-phased-person exact two-slice switch posteriors (fixes PPS P1 omission).
        p_s_by_person: list[np.ndarray] = []
        for r in range(self.k_phased):
            if not np.isfinite(l_flip_p):
                p_s_by_person.append(np.zeros(B - 1, dtype=np.float64))
                continue
            flip_r = np.arange(self.n_phi) ^ (1 << r)
            a_fr = a_t[:, :, flip_r] + l_flip_p
            for q_slot in range(self.k_phased):
                if q_slot == r:
                    continue
                fl_q = np.arange(self.n_phi) ^ (1 << q_slot)
                a_fr = np.logaddexp(a_fr + l_stay_p, a_fr[:, :, fl_q] + l_flip_p)
            p_s_by_person.append(
                self._fhmm_two_slice_switch(
                    a_fr, b_nxt, self.asym[:, r], log_full, l_stay_z, l_c2n, l_n2c, l_n2n
                )
            )

        # Exact cut-level probability that AT LEAST ONE phased participant has an identifiable switch.
        if self.k_phased == 1:
            p_s_cut_any = p_s_by_person[0]
        elif self.k_phased == 2:
            if np.isfinite(l_flip_p):
                flip_both = np.arange(self.n_phi) ^ 3
                a_both = a_t[:, :, flip_both] + 2.0 * l_flip_p
                asym_both = self.asym[:, 0] & self.asym[:, 1]
                p_s_both = self._fhmm_two_slice_switch(
                    a_both, b_nxt, asym_both, log_full, l_stay_z, l_c2n, l_n2c, l_n2n
                )
                p_s_cut_any = np.clip(p_s_by_person[0] + p_s_by_person[1] - p_s_both, 0.0, 1.0)
            else:
                p_s_cut_any = np.zeros(B - 1, dtype=np.float64)
        else:  # pragma: no cover - layouts are restricted to PDS/PSS/PDDS/PPS
            p_s_cut_any = np.clip(sum(p_s_by_person), 0.0, 1.0)

        exp_switches_by_person = tuple(float(p.sum()) for p in p_s_by_person)
        s_cut_by_person = tuple(credible_interval(p, edges_cm) for p in p_s_by_person)

        return dict(
            post=dict(zip(HYPOTHESES, [float(v) for v in post])),
            map_class=HYPOTHESES[int(np.argmax(post))],
            map_prob=float(np.max(post)),
            full_margin=full_margin,
            exp_boundaries=float(p_b_cut.sum()),
            exp_switches_p0=exp_switches_by_person[0],
            exp_switches_by_person=exp_switches_by_person,
            exp_switches_total=float(sum(exp_switches_by_person)),
            p_b_cut=p_b_cut,
            p_s_cut_any=p_s_cut_any,
            p_s_cut_by_person=tuple(p_s_by_person),
            b_any=credible_interval(p_b_cut, edges_cm),
            s_any=credible_interval(p_s_cut_any, edges_cm),
            s_any_p0=s_cut_by_person[0],
            s_cut_by_person=s_cut_by_person,
            bin_common=bin_common,
            bin_orientable=bin_orientable,
            bin_col0_conditional=bin_col0_cond,
            bin_col0=bin_col0,
        )

    # ------------------------------------------------------------------
    # Explicit O(B^2 * S) enumeration (verification helper)
    # ------------------------------------------------------------------
    def enum_combined(self, E_view: np.ndarray, tau: float = 1.0) -> tuple[float, int]:
        """Explicit O(B^2 * S) sum-product enumeration over all (b, s) pairs for M3."""
        L = np.asarray(E_view, dtype=np.float64) * float(tau)
        B = L.shape[0]
        K = B - 1
        prefix, suffix, _ = self._prefixes(L)
        p = prefix[1:B]
        q = suffix[1:B]

        acc_terms: list[float] = []
        valid_count = 0

        for Z_L, Z_R, ZLa_list, ZRa_list in (
            (self.C, self.N, self.C_asym, self.N_asym),
            (self.N, self.C, self.N_asym, self.C_asym),
        ):
            for r in range(self.k_phased):
                ZLa = ZLa_list[r]
                ZRa = ZRa_list[r]
                flip = np.arange(self.n_phi) ^ (1 << r)
                for b in range(K):
                    for s in range(K):
                        if s < b:
                            if len(ZLa) == 0:
                                continue
                            valid_count += self.n_phi * len(ZLa) * len(Z_R)
                            left = p[s, ZLa, :] + (p[b, ZLa, :][:, flip] - p[s, ZLa, :][:, flip])
                            right = q[b, Z_R, :][:, flip]
                            acc_terms.append(float(_lse(_lse(left, axis=0) + _lse(right, axis=0))))
                        elif s == b:
                            if len(ZLa) == 0 or len(ZRa) == 0:
                                continue
                            valid_count += self.n_phi * len(ZLa) * len(ZRa)
                            left = p[b, ZLa, :]
                            right = q[b, ZRa, :][:, flip]
                            acc_terms.append(float(_lse(_lse(left, axis=0) + _lse(right, axis=0))))
                        else:
                            if len(ZRa) == 0:
                                continue
                            valid_count += self.n_phi * len(Z_L) * len(ZRa)
                            left = p[b, Z_L, :]
                            right = (p[s, ZRa, :] - p[b, ZRa, :]) + q[s, ZRa, :][:, flip]
                            acc_terms.append(float(_lse(_lse(left, axis=0) + _lse(right, axis=0))))

        return (float(_lse(acc_terms) - math.log(valid_count)) if valid_count else -np.inf), valid_count


@lru_cache(maxsize=16)
def factored_model(layout: str, error: float = 0.01) -> FactoredModel:
    """Return a cached FactoredModel (bounded LRU cache, maxsize=16)."""
    return FactoredModel(layout, error=float(error))

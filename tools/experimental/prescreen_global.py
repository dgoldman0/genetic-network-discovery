#!/usr/bin/env python3
"""Experimental global OOF-SVD pre-screener and uniform-mask 22-autosome duplicate guard.

Operates strictly on a prepared Adaptive Kinship packed bundle directory
(panel.tsv, markers.snp, panel.npz — e.g. from pack_panel.py or merge_panels.py)
with zero archive-specific metadata or geographic assumptions:

  1. Exact overlap and mismatch counts across 3 disjoint chromosome folds
     (chrom % 3 == 0, 1, 2) for all markers and transversions. NumPy is the
     default. Optional ROCm or CUDA counting leaves the statistical analysis on CPU.
  2. Uniform-overlap-mask 22-autosome duplicate-skeleton guard: when screening
     query rows against a larger panel (--query-bundle / --query-ids) or mixed-
     density bundles (--uniform-bundle-mask), per-chromosome unrelated baseline
     medians are centered strictly on the uniform marker overlap so sparse-grid
     cohorts (e.g. 1240K) mixed with denser grids (e.g. 2M) do not deflate the
     denominator and hide true ~0.50 duplicates.
  3. Three-fold out-of-fold randomized low-rank symmetric SVD mismatch model
     with MAD z-score calibration (all SNPs and transversions) and an N x rank
     ancestry embedding (embedding.npz) reusable by stage2_validate.py.
     Supports optional reference-basis Nyström projection (--basis-col /
     --basis-ids) so dense connected pedigrees can be projected out-of-sample
     onto a kin-free ancestry basis without distorting SVD axes or embeddings.

Requires only Python 3.10+ and NumPy by default. Emits review files only.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from contextlib import nullcontext
import csv
from dataclasses import dataclass
from hashlib import sha256
import math
from pathlib import Path
from time import monotonic

import numpy as np


@dataclass(frozen=True)
class AutosomalMap:
    idx: np.ndarray        # original 0-based marker indices in markers.snp
    chrom: np.ndarray      # int16 autosomes 1..22
    cm: np.ndarray         # float64 genetic position in cM
    bp: np.ndarray         # int32 physical position
    tv: np.ndarray         # bool transversion indicator
    sub_class: np.ndarray  # Unicode 3-char unordered allele class ("C/T", "A/G", ...)
    total_markers: int     # total lines in markers.snp


def file_sha256(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(4 << 20), b""):
            h.update(block)
    return h.hexdigest()


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def load_autosomal_map(snp_path: Path, exclude_regions: bool = True) -> AutosomalMap:
    """Parse EIGENSTRAT .snp into sorted autosomes 1..22 with standard MHC/inv8 exclusions."""
    idx_l, chrom_l, cm_raw_l, bp_l, tv_l, cls_l = [], [], [], [], [], []
    total = 0
    with snp_path.open(encoding="utf-8") as f:
        for line in f:
            parts = line.split()
            if not parts:
                continue
            total += 1
            if len(parts) < 6:
                raise ValueError(f"{snp_path}:{total}: expected >= 6 whitespace-separated columns")
            c = int(parts[1])
            gpos = float(parts[2])
            bp = int(float(parts[3]))
            a, b = parts[4].upper(), parts[5].upper()
            if not 1 <= c <= 22:
                continue
            if exclude_regions and (
                (c == 6 and 25_000_000 <= bp <= 35_000_000)
                or (c == 8 and 7_000_000 <= bp <= 13_000_000)
            ):
                continue
            if a not in ("A", "C", "G", "T") or b not in ("A", "C", "G", "T") or a == b:
                continue
            idx_l.append(total - 1)
            chrom_l.append(c)
            cm_raw_l.append(gpos)
            bp_l.append(bp)
            s_pair = f"{a}/{b}" if a < b else f"{b}/{a}"
            cls_l.append(s_pair)
            tv_l.append(s_pair not in ("A/G", "C/T"))

    if not idx_l:
        raise ValueError(f"No valid biallelic autosomal markers found in {snp_path}")
    chrom = np.asarray(chrom_l, dtype=np.int32)
    if np.any(np.diff(chrom) < 0):
        raise ValueError(f"{snp_path} must be sorted by chromosome")
    cm_arr = np.asarray(cm_raw_l, dtype=np.float64)
    if not np.isfinite(cm_arr).all():
        raise ValueError(f"{snp_path} contains non-finite genetic positions")
    # Standard EIGENSTRAT uses Morgans (max ~3.0); convert to cM if max <= 10.
    if float(cm_arr.max()) <= 10.0:
        cm_arr = cm_arr * 100.0
    return AutosomalMap(
        idx=np.asarray(idx_l, dtype=np.int64),
        chrom=chrom,
        cm=cm_arr,
        bp=np.asarray(bp_l, dtype=np.int32),
        tv=np.asarray(tv_l, dtype=bool),
        sub_class=np.asarray(cls_l, dtype="<U3"),
        total_markers=total,
    )


def load_packed_bundle(
    bundle_dir: Path,
    *,
    het_policy: str = "pseudo-haploid",
    seed: int = 2026,
    exclude_regions: bool = True,
    primary_only: bool = True,
) -> tuple[list[dict[str, str]], AutosomalMap, np.ndarray, dict[str, str], int]:
    """Load and verify a packed Adaptive Kinship bundle into compact (N, M) uint8 calls {0, 1, 2=missing}."""
    if het_policy not in ("pseudo-haploid", "missing", "reject"):
        raise ValueError(f"Invalid het_policy: {het_policy!r}")
    roster_p = bundle_dir / "panel.tsv"
    snp_p = bundle_dir / "markers.snp"
    npz_p = bundle_dir / "panel.npz"
    for p in (roster_p, snp_p, npz_p):
        if not p.is_file():
            raise FileNotFoundError(f"Bundle {bundle_dir} missing required file: {p.name}")

    digests = {
        "panel.tsv": file_sha256(roster_p),
        "markers.snp": file_sha256(snp_p),
        "panel.npz": file_sha256(npz_p),
    }

    with roster_p.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not reader.fieldnames or not {"genetic_id", "master_id"} <= set(reader.fieldnames):
            raise ValueError(f"{roster_p} must contain 'genetic_id' and 'master_id' columns")
        all_rows = list(reader)
    if not all_rows:
        raise ValueError(f"Empty panel.tsv in {bundle_dir}")

    smap = load_autosomal_map(snp_p, exclude_regions=exclude_regions)
    expected_bytes = (smap.total_markers + 3) // 4

    with np.load(npz_p, allow_pickle=False) as z:
        if "snp_sha256" in z and str(z["snp_sha256"]) != digests["markers.snp"]:
            raise ValueError(
                f"snp_sha256 mismatch in {npz_p}: {z['snp_sha256']} != {digests['markers.snp']}"
            )
        gids = [str(x) for x in z["genetic_id"]]
        packed = z["packed_mat"]
        if packed.ndim != 2 or packed.dtype != np.uint8:
            raise ValueError(f"Expected 2D uint8 packed_mat, got shape={packed.shape} dtype={packed.dtype}")
        if packed.shape[1] != expected_bytes:
            raise ValueError(
                f"packed_mat width ({packed.shape[1]}) != expected bytes for {smap.total_markers} markers ({expected_bytes})"
            )
        if [r["genetic_id"] for r in all_rows] != gids:
            raise ValueError("panel.tsv genetic_id order does not match panel.npz")

        if primary_only:
            keep_idx = [i for i, r in enumerate(all_rows) if (r.get("role") or "PRIMARY").strip() == "PRIMARY"]
        else:
            keep_idx = list(range(len(all_rows)))
        if len(keep_idx) < 4:
            raise ValueError(f"Need at least 4 profiles to screen (got {len(keep_idx)})")
        rows = [all_rows[i] for i in keep_idx]

        # Each table entry expands one packed byte to four adjacent calls.
        # Keep heterozygotes distinct (3) until AFTER marker selection so
        # excluded sites and padding never consume random draws or fail QC.
        shifts = np.array([6, 4, 2, 0], dtype=np.uint8)
        raw_codes = (np.arange(256, dtype=np.uint8)[:, None] >> shifts) & 3
        words = np.array([0, 3, 1, 2], dtype=np.uint8)[raw_codes].view(np.uint32).ravel()
        scratch = np.empty(expected_bytes, dtype=np.uint32)
        decoded = scratch.view(np.uint8)
        G = np.empty((len(keep_idx), len(smap.idx)), dtype=np.uint8)

        # Most maps retain a few long ranges. Fragmented maps use one
        # indexed gather instead of a Python loop over many short slices.
        cuts = np.flatnonzero(np.diff(smap.idx) != 1) + 1
        spans = []
        if len(cuts) < 64:
            bounds = [0, *cuts.tolist(), len(smap.idx)]
            spans = [(slice(lo, hi), slice(smap.idx[lo], smap.idx[hi - 1] + 1))
                     for lo, hi in zip(bounds, bounds[1:])]
        rng = np.random.default_rng(seed)
        n_het_profiles = 0
        for out_i, src_i in enumerate(keep_idx):
            # uint8 indexes cover exactly the 256 entries. Clip mode lets
            # NumPy write to scratch without a second bounds-check buffer.
            np.take(words, packed[src_i], out=scratch, mode="clip")
            row = G[out_i]
            if spans:
                for dst, src in spans:
                    row[dst] = decoded[src]
            else:
                np.take(decoded, smap.idx, out=row, mode="clip")
            if row.max() == 3:
                het = row == 3
                n_het_profiles += 1
                if het_policy == "reject":
                    raise ValueError(
                        f"Heterozygous genotypes detected in {rows[out_i]['genetic_id']} "
                        f"({int(het.sum())} sites); pass --het-policy pseudo-haploid or missing"
                    )
                if het_policy == "pseudo-haploid":
                    row[het] = rng.integers(0, 2, size=int(het.sum()), dtype=np.uint8)
                else:
                    row[het] = 2

    return rows, smap, G, digests, n_het_profiles


def load_id_file(path: Path) -> list[str]:
    """Load genetic_ids from either a newline-delimited list or a TSV with genetic_id/id/person."""
    if not path.is_file():
        raise FileNotFoundError(f"ID list file not found: {path}")
    lines = [ln.strip() for ln in path.read_text(encoding="utf-8").splitlines()]
    nonempty = [ln for ln in lines if ln and not ln.startswith("#")]
    if not nonempty:
        return []
    if "\t" in nonempty[0]:
        with path.open(encoding="utf-8", newline="") as f:
            rd = csv.DictReader(f, delimiter="\t")
            if not rd.fieldnames:
                return []
            id_col = next((c for c in ("genetic_id", "id", "person") if c in rd.fieldnames), rd.fieldnames[0])
            out: list[str] = []
            for r in rd:
                v = (r.get(id_col) or "").strip()
                if v:
                    out.append(v)
            return out
    return [ln.split()[0] for ln in nonempty]


def rand_sym_eig(M: np.ndarray, k: int, n_iter: int = 3, seed: int = 42) -> tuple[np.ndarray, np.ndarray]:
    """Return (U, vals) for rank-k symmetric truncated eigendecomposition sorted by |val| desc."""
    n = M.shape[0]
    k_eff = min(k, max(1, n - 1))
    if n <= k_eff + 16:
        vals, vecs = np.linalg.eigh(0.5 * (M + M.T))
        idx = np.argsort(np.abs(vals))[::-1][:k_eff]
        return vecs[:, idx].astype(np.float32), vals[idx].astype(np.float32)
    rng = np.random.default_rng(seed)
    p = min(k_eff + 12, n - 1)
    Q = rng.standard_normal((n, p)).astype(np.float32)
    Q, _ = np.linalg.qr(Q, mode="reduced")
    for _ in range(n_iter):
        Z = M @ Q
        Q, _ = np.linalg.qr(Z, mode="reduced")
    B = Q.T @ (M @ Q)
    B = 0.5 * (B + B.T)
    vals, vecs = np.linalg.eigh(B)
    idx = np.argsort(np.abs(vals))[::-1][:k_eff]
    U = (Q @ vecs[:, idx]).astype(np.float32)
    return U, vals[idx].astype(np.float32)


def rand_sym_lowrank(M: np.ndarray, k: int, n_iter: int = 3, seed: int = 42) -> np.ndarray:
    """Rank-k symmetric truncated eigendecomposition via randomized subspace iteration."""
    U, w = rand_sym_eig(M, k, n_iter=n_iter, seed=seed)
    return (U * w[None, :]) @ U.T


def rand_sym_embedding(M: np.ndarray, k: int, n_iter: int = 3, seed: int = 99) -> np.ndarray:
    """Return N x k_eff weighted spectral coordinates for nearest-ancestry peer lookup."""
    U, w = rand_sym_eig(M, k, n_iter=n_iter, seed=seed)
    sw = np.sqrt(np.maximum(np.abs(w), 1e-12)).astype(np.float32)
    return (U * sw[None, :]).astype(np.float32)


def _accumulate_gemm_block(G_left: np.ndarray, G_right: np.ndarray, chunk: int = 16384) -> tuple[np.ndarray, np.ndarray]:
    """Exact overlap and mismatch counts between G_left (Q, M) and G_right (N, M) with {0, 1, 2=missing}."""
    q, m = G_left.shape
    n = G_right.shape[0]
    ov = np.zeros((q, n), dtype=np.float32)
    d = np.zeros((q, n), dtype=np.float32)
    same = G_left is G_right
    for s in range(0, m, chunk):
        e = min(s + chunk, m)
        sub_l = G_left[:, s:e]
        ml = (sub_l != 2).astype(np.float32)
        gl = (sub_l == 1).astype(np.float32)
        if same:
            ov += ml @ ml.T
            gm = gl @ ml.T
            d += gm + gm.T - 2.0 * (gl @ gl.T)
        else:
            sub_r = G_right[:, s:e]
            mr = (sub_r != 2).astype(np.float32)
            gr = (sub_r == 1).astype(np.float32)
            ov += ml @ mr.T
            d += (gl @ mr.T) + (ml @ gr.T) - 2.0 * (gl @ gr.T)
    return ov, d


def run_identity_audit(
    G: np.ndarray,
    smap: AutosomalMap,
    gids: list[str],
    *,
    query_idx: np.ndarray | None = None,
    uniform_marker_mask: np.ndarray | None = None,
    min_chr_ov: int = 30,
    min_center_ov: int = 100,
    min_obs_chroms: int = 12,
    hold_chroms: int = 18,
    le65_threshold: float = 0.65,
    hold_median: float = 0.60,
    review_median: float = 0.65,
    review_le65_frac: float = 0.75,
    center_sample: int = 100_000,
    seed: int = 100,
    chunk: int = 16384,
    count_block=_accumulate_gemm_block,
) -> tuple[list[dict], list[dict], int]:
    """22-autosome duplicate-skeleton guard with optional uniform-overlap marker masking.

    When query_idx is provided, only pairs involving at least one query row are evaluated
    and unrelated per-chromosome baseline medians are centered strictly over query x all
    pairs on the uniform marker mask (preventing mixed-density 1240K/2M denominator bias).
    """
    n = G.shape[0]
    if uniform_marker_mask is not None:
        keep_m = np.flatnonzero(uniform_marker_mask)
        if len(keep_m) == 0:
            raise ValueError("Uniform marker mask retained zero autosomal sites")
        G_use = np.ascontiguousarray(G[:, keep_m])
        chrom_use = smap.chrom[keep_m]
    else:
        G_use = G
        chrom_use = smap.chrom

    if query_idx is not None:
        q_idx = np.asarray(query_idx, dtype=np.int64)
        G_q = np.ascontiguousarray(G_use[q_idx])
        Q = len(q_idx)
        is_query = np.zeros(n, dtype=bool)
        is_query[q_idx] = True
    else:
        q_idx = np.arange(n, dtype=np.int64)
        G_q = G_use
        Q = n
        is_query = np.ones(n, dtype=bool)

    dup_obs = np.zeros((Q, n), dtype=np.int8)
    dup_le65 = np.zeros((Q, n), dtype=np.int8)
    dup_min = np.full((Q, n), np.inf, dtype=np.float32)
    dup_max = np.full((Q, n), -np.inf, dtype=np.float32)
    ratios_chr = np.full((22, Q, n), np.nan, dtype=np.float32)

    centers: list[dict] = []
    for c in range(1, 23):
        lo, hi = np.searchsorted(chrom_use, (c, c + 1))
        n_m = int(hi - lo)
        if n_m == 0:
            centers.append(dict(chrom=c, markers=0, median="NA"))
            continue
        ov_c, d_c = count_block(G_q[:, lo:hi], G_use[:, lo:hi], chunk=chunk)

        # Compute unrelated baseline median strictly on non-self pairs
        if Q * n <= center_sample:
            ri_grid, rj_grid = np.meshgrid(np.arange(Q), np.arange(n), indexing="ij")
            ri = ri_grid.ravel()
            rj = rj_grid.ravel()
        else:
            rng_c = np.random.default_rng(seed + c)
            ri = rng_c.integers(0, Q, size=center_sample)
            rj = rng_c.integers(0, n, size=center_sample)
        non_self = q_idx[ri] != rj
        ok_s = non_self & (ov_c[ri, rj] >= min_center_ov)
        if not ok_s.any():
            ok_s = non_self & (ov_c[ri, rj] >= min_chr_ov)
        if not ok_s.any():
            centers.append(dict(chrom=c, markers=n_m, median="NA"))
            continue
        rates_s = d_c[ri[ok_s], rj[ok_s]] / ov_c[ri[ok_s], rj[ok_s]]
        center = float(np.median(rates_s))
        if center <= 0.0:
            centers.append(dict(chrom=c, markers=n_m, median="NA"))
            continue
        centers.append(dict(chrom=c, markers=n_m, median=round(center, 6)))

        has_ov = ov_c >= min_chr_ov
        with np.errstate(divide="ignore", invalid="ignore"):
            rat = np.where(has_ov, (d_c / ov_c) / center, np.nan).astype(np.float32)
        ratios_chr[c - 1] = rat
        dup_obs += has_ov.astype(np.int8)
        dup_le65 += (has_ov & (rat <= le65_threshold)).astype(np.int8)
        dup_min = np.where(has_ov, np.minimum(dup_min, np.nan_to_num(rat, nan=np.inf)), dup_min)
        dup_max = np.where(has_ov, np.maximum(dup_max, np.nan_to_num(rat, nan=-np.inf)), dup_max)

    # Vectorized candidate extraction (avoid O(Q * N) Python loop on clean pairs)
    cand_mask = (
        (dup_obs >= min_obs_chroms)
        & ((dup_le65 / np.maximum(dup_obs, 1)) >= review_le65_frac)
    )
    qi_hits, j_hits = np.where(cand_mask)
    seen: set[tuple[int, int]] = set()
    dup_rows: list[dict] = []
    for qi, j in zip(qi_hits.tolist(), j_hits.tolist()):
        i = int(q_idx[qi])
        if i == j:
            continue
        pk = (i, j) if i < j else (j, i)
        if pk in seen:
            continue
        seen.add(pk)
        vals = ratios_chr[:, qi, j]
        finite = vals[np.isfinite(vals)]
        if len(finite) < min_obs_chroms:
            continue
        med_r = float(np.median(finite))
        if med_r > review_median:
            continue
        obs_c = int(dup_obs[qi, j])
        n_le = int(dup_le65[qi, j])
        min_r = float(dup_min[qi, j])
        max_r = float(dup_max[qi, j])
        if obs_c >= hold_chroms and n_le >= hold_chroms and med_r <= hold_median:
            status = "hold"
        elif med_r <= hold_median:
            status = "sparse_hold"
        else:
            status = "review"
        a_id, b_id = sorted((gids[pk[0]], gids[pk[1]]))
        dup_rows.append(dict(
            a=a_id, b=b_id, status=status,
            observed_chroms=obs_c, n_le65=n_le,
            min_ratio=round(min_r, 4), median_ratio=round(med_r, 4), max_ratio=round(max_r, 4),
        ))

    dup_rows.sort(key=lambda r: (r["status"] != "hold", r["median_ratio"], r["a"], r["b"]))
    return centers, dup_rows, int(G_use.shape[1])


def _sample_offdiag_median(ov_rr: np.ndarray, seed: int, max_sample: int = 100_000) -> float:
    """Deterministic median overlap over off-diagonal reference pairs with ov >= 50."""
    nr = ov_rr.shape[0]
    if nr < 2:
        return 50.0
    if nr * (nr - 1) <= 2 * max_sample:
        ri, rj = np.triu_indices(nr, k=1)
    else:
        rng = np.random.default_rng(seed)
        ri = rng.integers(0, nr, size=max_sample)
        rj = rng.integers(0, nr, size=max_sample)
        keep = ri != rj
        ri, rj = ri[keep], rj[keep]
    vals = ov_rr[ri, rj]
    ok = vals >= 50
    return float(np.median(vals[ok])) if ok.any() else 50.0


def _prepare_ref_projection_blocks(
    d_mat: np.ndarray,
    ov_mat: np.ndarray,
    R: np.ndarray,
    Q: np.ndarray,
    r_pos_by_idx: dict[int, int],
    hold_idx_pairs: list[tuple[int, int]],
) -> tuple[np.ndarray, np.ndarray, float]:
    """Build imputed P_RR (nR x nR) and P_QR (nQ x nR) centered strictly on reference rows R."""
    nR = len(R)
    ov_rr = ov_mat[np.ix_(R, R)]
    d_rr = d_mat[np.ix_(R, R)]
    ok_rr = ov_rr >= 50
    np.fill_diagonal(ok_rr, False)
    gmean_r = float(np.sum(d_rr[ok_rr]) / max(float(np.sum(ov_rr[ok_rr])), 1.0)) if ok_rr.any() else 0.25

    ov_to_r = ov_mat[:, R]
    d_to_r = d_mat[:, R]
    with np.errstate(divide="ignore", invalid="ignore"):
        P_to_r = np.where(ov_to_r >= 50, d_to_r / ov_to_r, np.nan).astype(np.float32)
    # Mask self-entries on R diagonal and any duplicate holds hitting R columns before median centering
    P_to_r[R, np.arange(nR)] = np.nan
    for hi_i, hi_j in hold_idx_pairs:
        if hi_j in r_pos_by_idx:
            P_to_r[hi_i, r_pos_by_idx[hi_j]] = np.nan
        if hi_i in r_pos_by_idx:
            P_to_r[hi_j, r_pos_by_idx[hi_i]] = np.nan

    ref_med = np.full(P_to_r.shape[0], gmean_r, dtype=np.float32)
    has_obs = np.isfinite(P_to_r).any(axis=1)
    if has_obs.any():
        ref_med[has_obs] = np.nanmedian(P_to_r[has_obs], axis=1).astype(np.float32)
    miss = ~np.isfinite(P_to_r)
    if miss.any():
        P_to_r[miss] = (0.5 * (ref_med[:, None] + ref_med[R][None, :]))[miss]

    P_rr = np.ascontiguousarray(P_to_r[R])
    P_qr = np.ascontiguousarray(P_to_r[Q])
    return P_rr, P_qr, gmean_r


def fit_oof_svd(
    G: np.ndarray,
    smap: AutosomalMap,
    *,
    rank: int = 25,
    svd_iter: int = 3,
    seed: int = 42,
    emb_seed: int = 99,
    cal_seed: int = 777,
    chunk: int = 16384,
    group_ids: np.ndarray | None = None,
    hold_idx_pairs: list[tuple[int, int]] = (),
    basis_idx: np.ndarray | None = None,
    min_ov_all: int = 20_000,
    min_ov_tv: int = 4_000,
    count_block=_accumulate_gemm_block,
) -> dict:
    """Single-pass 3-fold chromosome-OOF low-rank SVD mismatch model for all SNPs and TVs.

    When basis_idx is supplied (a proper subset of rows with len >= 4), each fold's
    truncated symmetric eigendecomposition is fitted strictly on basis_idx x basis_idx
    and the remaining rows are projected out-of-sample via Wigner-damped Nyström
    extension, preventing large connected pedigrees outside basis_idx from distorting
    ancestry axes or spectral embeddings.
    """
    n = G.shape[0]
    R: np.ndarray | None = None
    Q: np.ndarray | None = None
    is_basis: np.ndarray | None = None
    r_pos_by_idx: dict[int, int] = {}
    if basis_idx is not None:
        r_arr = np.unique(np.asarray(basis_idx, dtype=np.int64))
        if r_arr.ndim != 1 or len(r_arr) < 4:
            raise ValueError(f"Reference basis requires at least 4 unique profiles (got {len(r_arr)})")
        if int(r_arr.min()) < 0 or int(r_arr.max()) >= n:
            raise ValueError("basis_idx contains out-of-range profile indices")
        if len(r_arr) < n:
            R = r_arr
            is_basis = np.zeros(n, dtype=bool)
            is_basis[R] = True
            Q = np.flatnonzero(~is_basis)
            r_pos_by_idx = {int(orig): pos for pos, orig in enumerate(R.tolist())}

    fold_ov_all = [np.zeros((n, n), dtype=np.float32) for _ in range(3)]
    fold_d_all = [np.zeros((n, n), dtype=np.float32) for _ in range(3)]
    fold_ov_tv = [np.zeros((n, n), dtype=np.float32) for _ in range(3)]
    fold_d_tv = [np.zeros((n, n), dtype=np.float32) for _ in range(3)]

    for c in range(1, 23):
        f_idx = c % 3
        lo, hi = np.searchsorted(smap.chrom, (c, c + 1))
        if hi <= lo:
            continue
        # The NumPy counter can share both masks and exploit symmetry only
        # when the two inputs are the same view.
        chromosome = G[:, lo:hi]
        ov_c, d_c = count_block(chromosome, chromosome, chunk=chunk)
        fold_ov_all[f_idx] += ov_c
        fold_d_all[f_idx] += d_c

        tv_idx = np.flatnonzero(smap.tv[lo:hi]) + lo
        if len(tv_idx) > 0:
            G_tv_c = G[:, tv_idx]
            ov_t, d_t = count_block(G_tv_c, G_tv_c, chunk=chunk)
            fold_ov_tv[f_idx] += ov_t
            fold_d_tv[f_idx] += d_t

    def _fit_mode(fold_ov, fold_d, label: str, min_ov_cal: int, make_emb: bool):
        tot_ov = fold_ov[0] + fold_ov[1] + fold_ov[2]
        tot_d = fold_d[0] + fold_d[1] + fold_d[2]
        tot_e = np.zeros((n, n), dtype=np.float32)
        n_basis = len(R) if R is not None else n

        global_means = []
        for f in range(3):
            if R is not None:
                ov_f_rr = fold_ov[f][np.ix_(R, R)]
                d_f_rr = fold_d[f][np.ix_(R, R)]
                ok_f = ov_f_rr >= 50
                np.fill_diagonal(ok_f, False)
                num = float(np.sum(d_f_rr[ok_f]))
                den = float(np.sum(ov_f_rr[ok_f]))
            else:
                ok_f = fold_ov[f] >= 50
                num = float(np.sum(fold_d[f][ok_f]))
                den = float(np.sum(fold_ov[f][ok_f]))
            global_means.append(num / max(den, 1.0) if den > 0 else 0.25)

        for f in range(3):
            ov_out = tot_ov - fold_ov[f]
            d_out = tot_d - fold_d[f]
            if R is not None:
                assert Q is not None
                P_rr, P_qr, gmean_out = _prepare_ref_projection_blocks(
                    d_out, ov_out, R, Q, r_pos_by_idx, hold_idx_pairs,
                )
                U_r, lam_r = rand_sym_eig(P_rr, rank, n_iter=svd_iter, seed=seed + f)
                med_ov_r = _sample_offdiag_median(ov_out[np.ix_(R, R)], seed=seed + 300 + f)
                sig_r = math.sqrt(max(gmean_out * (1.0 - gmean_out), 0.01) / max(med_ov_r, 1.0))
                alpha = max(sig_r * math.sqrt(float(len(R))), 1e-6)
                lam64 = lam_r.astype(np.float64)
                lam_inv = (lam64 / (lam64 * lam64 + alpha * alpha)).astype(np.float32)
                V = np.empty((n, len(lam_r)), dtype=np.float32)
                V[R] = U_r
                V[Q] = (P_qr @ U_r) * lam_inv[None, :]
                P_hat = (V * lam_r[None, :]) @ V.T
            else:
                ok = ov_out >= 50
                gmean_out = float(np.sum(d_out[ok]) / max(float(np.sum(ov_out[ok])), 1.0))
                with np.errstate(divide="ignore", invalid="ignore"):
                    P = np.where(ok, d_out / ov_out, np.nan).astype(np.float32)
                row_med = np.nanmedian(P, axis=1)
                row_med = np.where(np.isfinite(row_med), row_med, gmean_out).astype(np.float32)
                np.fill_diagonal(P, row_med)
                for hi_i, hi_j in hold_idx_pairs:
                    val_h = 0.5 * (row_med[hi_i] + row_med[hi_j])
                    P[hi_i, hi_j] = val_h
                    P[hi_j, hi_i] = val_h
                miss = ~np.isfinite(P)
                if miss.any():
                    P[miss] = (0.5 * (row_med[:, None] + row_med[None, :]))[miss]
                P_hat = rand_sym_lowrank(P, rank, n_iter=svd_iter, seed=seed + f)
            scale = global_means[f] / max(gmean_out, 1e-6)
            tot_e += fold_ov[f] * np.clip(P_hat * scale, 0.02, 0.499)

        emb = None
        if make_emb:
            if R is not None:
                assert Q is not None
                P_rr, P_qr, gmean_full = _prepare_ref_projection_blocks(
                    tot_d, tot_ov, R, Q, r_pos_by_idx, hold_idx_pairs,
                )
                U_r, lam_r = rand_sym_eig(P_rr, rank, n_iter=svd_iter, seed=emb_seed)
                med_ov_full = _sample_offdiag_median(tot_ov[np.ix_(R, R)], seed=emb_seed + 300)
                sig_full = math.sqrt(max(gmean_full * (1.0 - gmean_full), 0.01) / max(med_ov_full, 1.0))
                alpha_full = max(sig_full * math.sqrt(float(len(R))), 1e-6)
                lam64 = lam_r.astype(np.float64)
                lam_inv = (lam64 / (lam64 * lam64 + alpha_full * alpha_full)).astype(np.float32)
                sw = np.sqrt(np.maximum(np.abs(lam_r), 1e-12)).astype(np.float32)
                emb = np.empty((n, len(lam_r)), dtype=np.float32)
                emb[R] = U_r * sw[None, :]
                emb[Q] = ((P_qr @ U_r) * lam_inv[None, :]) * sw[None, :]
            else:
                ok_full = tot_ov >= 50
                gm = float(np.sum(tot_d[ok_full]) / max(float(np.sum(tot_ov[ok_full])), 1.0))
                with np.errstate(divide="ignore", invalid="ignore"):
                    Pf = np.where(ok_full, tot_d / tot_ov, np.nan).astype(np.float32)
                rm = np.nanmedian(Pf, axis=1)
                rm = np.where(np.isfinite(rm), rm, gm).astype(np.float32)
                np.fill_diagonal(Pf, rm)
                for hi_i, hi_j in hold_idx_pairs:
                    val_h = 0.5 * (rm[hi_i] + rm[hi_j])
                    Pf[hi_i, hi_j] = val_h
                    Pf[hi_j, hi_i] = val_h
                ms = ~np.isfinite(Pf)
                if ms.any():
                    Pf[ms] = (0.5 * (rm[:, None] + rm[None, :]))[ms]
                emb = rand_sym_embedding(Pf, rank, n_iter=svd_iter, seed=emb_seed)

        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = np.where(tot_e > 0, tot_d / tot_e, np.nan).astype(np.float32)
            p_exp = np.where(tot_ov > 0, np.clip(tot_e / tot_ov, 0.01, 0.499), 0.25)
            sd_bin = np.sqrt(np.maximum(tot_e * (1.0 - p_exp), 1.0))
            z_raw = ((tot_e - tot_d) / sd_bin).astype(np.float32)

        # Robust MAD calibration on background pairs
        n_pairs_total = n * (n - 1) // 2
        if n_pairs_total <= 400_000:
            ci, cj = np.triu_indices(n, k=1)
        else:
            rng_cal = np.random.default_rng(cal_seed)
            ci = rng_cal.integers(0, n, size=400_000)
            cj = rng_cal.integers(0, n, size=400_000)
            swap = ci > cj
            ci, cj = np.where(swap, cj, ci), np.where(swap, ci, cj)
        cmask = (ci < cj) & (tot_ov[ci, cj] >= min_ov_cal) & np.isfinite(z_raw[ci, cj])
        if group_ids is not None:
            cross_g = cmask & (group_ids[ci] != group_ids[cj])
            if int(cross_g.sum()) >= 50:
                cmask = cross_g
        elif is_basis is not None:
            basis_bg = cmask & is_basis[ci] & is_basis[cj]
            if int(basis_bg.sum()) >= 50:
                cmask = basis_bg
        if int(cmask.sum()) < 10:
            cmask = (ci < cj) & (tot_ov[ci, cj] >= 50) & np.isfinite(z_raw[ci, cj])
        vals = z_raw[ci[cmask], cj[cmask]]
        if len(vals) == 0:
            med_z, mad_z = 0.0, 1.0
        else:
            med_z = float(np.median(vals))
            mad_z = float(np.median(np.abs(vals - med_z))) * 1.4826
        z_cal = ((z_raw - med_z) / max(mad_z, 1.0)).astype(np.float32)
        cal = dict(
            mode=label, rank=min(rank, max(1, n_basis - 1)), bg_pairs=int(cmask.sum()),
            med_z=round(med_z, 4), mad_scale=round(mad_z, 4),
        )
        return tot_ov, ratio, z_cal, emb, cal

    ov_all, r_all, z_all, emb, cal_all = _fit_mode(fold_ov_all, fold_d_all, "all", min_ov_all, True)
    ov_tv, r_tv, z_tv, _, cal_tv = _fit_mode(fold_ov_tv, fold_d_tv, "tv", min_ov_tv, False)
    return dict(
        ov_all=ov_all, r_all=r_all, z_all=z_all,
        ov_tv=ov_tv, r_tv=r_tv, z_tv=z_tv,
        embedding=emb, calibration=[cal_all, cal_tv],
        basis_profiles=len(R) if R is not None else n,
        basis_mode="reference_projection" if R is not None else "full",
    )


def main(argv: list[str] | None = None, *, load_bundle=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bundle", type=Path, required=True,
                    help="Packed Adaptive Kinship bundle directory (panel.tsv, markers.snp, panel.npz)")
    ap.add_argument("--out", type=Path, required=True, help="Fresh output directory")
    ap.add_argument("--count-backend", choices=("numpy", "rocm", "cuda"), default="numpy",
                    help="Count overlaps and mismatches with NumPy, AMD HIP or NVIDIA CUDA")
    ap.add_argument("--gpu-memory-mib", type=int,
                    help="GPU workspace cap in MiB (default 2048, at most half of free device memory)")
    ap.add_argument("--audit-counts", action="store_true",
                    help="Record each count matrix pair's shape, time and SHA-256 in count_audit.tsv")
    ap.add_argument("--het-policy", choices=("pseudo-haploid", "missing", "reject"),
                    default="pseudo-haploid",
                    help="How to handle diploid heterozygotes in packed_mat (default: pseudo-haploid)")
    ap.add_argument("--include-nonprimary", action="store_true",
                    help="Include non-PRIMARY rows from panel.tsv instead of PRIMARY only")
    ap.add_argument("--no-region-exclusions", action="store_true",
                    help="Disable default chr6 (25-35 Mb) and chr8 (7-13 Mb) exclusions")
    # Asymmetric query / uniform-mask duplicate-guard controls
    ap.add_argument("--query-bundle",
                    help="Restrict outputs and uniform duplicate-mask centering to rows with source_bundle == LABEL")
    ap.add_argument("--query-ids", type=Path,
                    help="Optional file of genetic_ids (newline list or TSV) to treat as query rows")
    ap.add_argument("--uniform-bundle-mask", action="store_true",
                    help="Center duplicate guard and SVD on autosomal sites observed in every source_bundle")
    ap.add_argument("--no-uniform-svd", action="store_true",
                    help="Keep full autosomal marker set for OOF-SVD even when --query-bundle/--query-ids/--uniform-bundle-mask is set")
    ap.add_argument("--identity-only", action="store_true",
                    help="Run only the 22-autosome duplicate-skeleton guard (skip OOF-SVD pre-screen)")
    # OOF-SVD reference-basis projection controls
    ap.add_argument("--basis-col", action="append", default=[], metavar="COL=VAL",
                    help="Fit OOF-SVD basis on panel.tsv rows matching COL=VAL (repeatable: OR within column, AND across columns) and project remaining rows out-of-sample")
    ap.add_argument("--basis-ids", type=Path,
                    help="Optional file of genetic_ids (newline list or TSV such as cohort_members.tsv) forming the OOF-SVD reference basis")
    # OOF-SVD & lead filter controls
    ap.add_argument("--rank", type=int, default=25, help="Truncated SVD rank k (default: 25)")
    ap.add_argument("--svd-iter", type=int, default=3, help="Randomized subspace iterations (default: 3)")
    ap.add_argument("--seed", type=int, default=42, help="Base deterministic RNG seed (default: 42)")
    ap.add_argument("--group-col",
                    help="Optional panel.tsv column (e.g. source_bundle) for cross-group calibration & filtering")
    ap.add_argument("--cross-group-only", action="store_true",
                    help="Emit only prescreen leads where a and b differ in --group-col")
    ap.add_argument("--max-ratio", type=float, default=0.975, help="Max OOF all-SNP ratio for leads (default: 0.975)")
    ap.add_argument("--min-z", type=float, default=4.5, help="Min calibrated all-SNP Z-score for leads (default: 4.5)")
    ap.add_argument("--min-z-tv", type=float, default=2.5, help="Min calibrated TV Z-score for leads (default: 2.5)")
    ap.add_argument("--min-ov-all", type=int, default=20_000, help="Min overlapping all SNPs (default: 20000)")
    ap.add_argument("--min-ov-tv", type=int, default=4_000, help="Min overlapping transversions (default: 4000)")
    ap.add_argument("--all-pairs", action="store_true",
                    help="Emit all qualifying-overlap pairs to prescreen_leads.tsv regardless of ratio/Z cutoffs")
    ap.add_argument("--save-ratio-matrix", action="store_true",
                    help="Also store full float32 r_all matrix in embedding.npz (auto-enabled when N <= 2000)")
    # Duplicate-guard thresholds
    ap.add_argument("--dup-min-chr-ov", type=int, default=30, help="Min per-chr SNP overlap for duplicate check")
    ap.add_argument("--dup-min-chroms", type=int, default=12, help="Min observed autosomes for duplicate flag")
    ap.add_argument("--dup-hold-chroms", type=int, default=18, help="Min autosomes <=0.65 for full hold")
    ap.add_argument("--dup-hold-median", type=float, default=0.60, help="Max median ratio for hold/sparse_hold")
    ap.add_argument("--dup-review-median", type=float, default=0.65, help="Max median ratio for review flag")
    args = ap.parse_args(argv)

    if args.out.exists() and any(args.out.iterdir()):
        raise ValueError(f"Output directory {args.out} already exists and is non-empty")
    if args.cross_group_only and not args.group_col:
        raise ValueError("--cross-group-only requires --group-col")
    if args.query_bundle and args.query_ids:
        raise ValueError("Specify at most one of --query-bundle or --query-ids")
    if args.basis_col and args.basis_ids:
        raise ValueError("Specify at most one of --basis-col or --basis-ids")
    if args.identity_only and (args.basis_col or args.basis_ids):
        raise ValueError("--basis-col/--basis-ids cannot be combined with --identity-only")

    t0 = monotonic()
    with counting_backend(args.count_backend, args.gpu_memory_mib) as counter:
        return _screen(args, t0, counter, load_bundle or load_packed_bundle)


def counting_backend(name, memory_mib):
    """Use the same pseudo-haploid counter for the prescreen and targeted fits."""
    if memory_mib is not None and (name == "numpy" or memory_mib < 1):
        raise ValueError("--gpu-memory-mib requires a GPU backend and a positive size")
    if name == "rocm":
        if __package__:
            from .prescreen_rocm import RocmCounter
        else:
            from prescreen_rocm import RocmCounter
        return RocmCounter(memory_mib or 2048)
    if name == "cuda":
        if __package__:
            from .prescreen_cuda import CudaCounter
        else:
            from prescreen_cuda import CudaCounter
        return CudaCounter(memory_mib or 2048)
    if name != "numpy":
        raise ValueError(f"Unknown counter {name}")
    return nullcontext(_accumulate_gemm_block)


def _screen(args: argparse.Namespace, t0: float, counter, load_bundle) -> int:
    audit: list[dict] = []

    def count_block(left, right, *, chunk):
        if not args.audit_counts:
            return counter(left, right, chunk=chunk)
        start = monotonic()
        ov, d = counter(left, right, chunk=chunk)
        counted = monotonic()
        digest = sha256(ov)
        digest.update(d)
        audit.append(dict(
            block=len(audit) + 1, left=len(left), right=len(right), markers=left.shape[1],
            sha256=digest.hexdigest(), count_seconds=round(counted - start, 6),
            hash_seconds=round(monotonic() - counted, 6),
        ))
        return ov, d

    rows, smap, G, digests, n_het = load_bundle(
        args.bundle,
        het_policy=args.het_policy,
        seed=args.seed + 2000,
        exclude_regions=not args.no_region_exclusions,
        primary_only=not args.include_nonprimary,
    )
    n, m = G.shape
    gids = [r["genetic_id"] for r in rows]
    gid_to_i = {g: i for i, g in enumerate(gids)}

    group_ids = None
    if args.group_col:
        if args.group_col not in rows[0]:
            raise ValueError(f"Column {args.group_col!r} not found in panel.tsv")
        group_ids = np.asarray([r[args.group_col] for r in rows])

    basis_idx = None
    if args.basis_col:
        filters: dict[str, set[str]] = defaultdict(set)
        for item in args.basis_col:
            if "=" not in item:
                raise ValueError(f"Expected COL=VAL for --basis-col, got {item!r}")
            col, val = item.split("=", 1)
            col, val = col.strip(), val.strip()
            if not col or not val:
                raise ValueError(f"Expected non-empty COL=VAL for --basis-col, got {item!r}")
            if col not in rows[0]:
                raise ValueError(f"Column {col!r} not found in panel.tsv")
            filters[col].add(val)
        b_list = [
            i for i, r in enumerate(rows)
            if all((r.get(c) or "").strip() in vals for c, vals in filters.items())
        ]
        if len(b_list) < 4:
            raise ValueError(f"--basis-col matched fewer than 4 profiles (got {len(b_list)})")
        basis_idx = np.asarray(b_list, dtype=np.int64)
    elif args.basis_ids:
        wanted_b = load_id_file(args.basis_ids)
        missing_b = [g for g in wanted_b if g not in gid_to_i]
        if missing_b:
            raise ValueError(f"Unknown genetic_ids in {args.basis_ids}: {missing_b[:5]}")
        uniq_b = list(dict.fromkeys(wanted_b))
        if len(uniq_b) < 4:
            raise ValueError(f"--basis-ids requires at least 4 unique profiles (got {len(uniq_b)})")
        basis_idx = np.asarray([gid_to_i[g] for g in uniq_b], dtype=np.int64)

    query_idx = None
    uniform_mask = None
    if args.query_bundle:
        if "source_bundle" not in rows[0]:
            raise ValueError("--query-bundle requires a 'source_bundle' column in panel.tsv")
        q_list = [i for i, r in enumerate(rows) if r["source_bundle"] == args.query_bundle]
        if not q_list:
            raise ValueError(f"No rows with source_bundle == {args.query_bundle!r}")
        query_idx = np.asarray(q_list, dtype=np.int64)
        uniform_mask = (G[query_idx] != 2).any(axis=0)
    elif args.query_ids:
        wanted = load_id_file(args.query_ids)
        missing = [g for g in wanted if g not in gid_to_i]
        if missing:
            raise ValueError(f"Unknown genetic_ids in {args.query_ids}: {missing[:5]}")
        if not wanted:
            raise ValueError(f"No genetic_ids found in {args.query_ids}")
        query_idx = np.asarray([gid_to_i[g] for g in dict.fromkeys(wanted)], dtype=np.int64)
        uniform_mask = (G[query_idx] != 2).any(axis=0)
    elif args.uniform_bundle_mask:
        if "source_bundle" not in rows[0]:
            raise ValueError("--uniform-bundle-mask requires a 'source_bundle' column in panel.tsv")
        bundles = sorted({r["source_bundle"] for r in rows})
        uniform_mask = np.ones(m, dtype=bool)
        for bname in bundles:
            b_idx = [i for i, r in enumerate(rows) if r["source_bundle"] == bname]
            uniform_mask &= (G[b_idx] != 2).any(axis=0)

    centers, dup_rows, dup_markers = run_identity_audit(
        G, smap, gids,
        count_block=count_block,
        query_idx=query_idx,
        uniform_marker_mask=uniform_mask,
        min_chr_ov=args.dup_min_chr_ov,
        min_obs_chroms=args.dup_min_chroms,
        hold_chroms=args.dup_hold_chroms,
        hold_median=args.dup_hold_median,
        review_median=args.dup_review_median,
        seed=args.seed + 100,
    )

    args.out.mkdir(parents=True, exist_ok=True)
    write_tsv(args.out / "identity_centers.tsv", centers, ["chrom", "markers", "median"])
    write_tsv(
        args.out / "identity_audit.tsv", dup_rows,
        ["a", "b", "status", "observed_chroms", "n_le65", "min_ratio", "median_ratio", "max_ratio"],
    )

    n_leads = 0
    cal_rows: list[dict] = []
    basis_mode = "none"
    basis_profiles = 0
    if not args.identity_only:
        hold_pairs = {(r["a"], r["b"]) for r in dup_rows if r["status"] in ("hold", "sparse_hold")}
        hold_idx_pairs = [(gid_to_i[a], gid_to_i[b]) for a, b in sorted(hold_pairs)]
        if uniform_mask is not None and not args.no_uniform_svd:
            keep_svd = np.flatnonzero(uniform_mask)
            G_svd = np.ascontiguousarray(G[:, keep_svd])
            smap_svd = AutosomalMap(
                idx=smap.idx[keep_svd], chrom=smap.chrom[keep_svd], cm=smap.cm[keep_svd],
                bp=smap.bp[keep_svd], tv=smap.tv[keep_svd], sub_class=smap.sub_class[keep_svd],
                total_markers=smap.total_markers,
            )
        else:
            G_svd, smap_svd = G, smap
        oof = fit_oof_svd(
            G_svd, smap_svd,
            count_block=count_block,
            rank=args.rank,
            svd_iter=args.svd_iter,
            seed=args.seed,
            emb_seed=args.seed + 57,
            cal_seed=args.seed + 735,
            group_ids=group_ids,
            hold_idx_pairs=hold_idx_pairs,
            basis_idx=basis_idx,
            min_ov_all=args.min_ov_all,
            min_ov_tv=args.min_ov_tv,
        )
        cal_rows = oof["calibration"]
        basis_mode = oof["basis_mode"]
        basis_profiles = oof["basis_profiles"]
        write_tsv(args.out / "calibration.tsv", cal_rows, ["mode", "rank", "bg_pairs", "med_z", "mad_scale"])

        ov_all, r_all, z_all = oof["ov_all"], oof["r_all"], oof["z_all"]
        ov_tv, r_tv, z_tv = oof["ov_tv"], oof["r_tv"], oof["z_tv"]

        ok_mask = (ov_all >= args.min_ov_all) & (ov_tv >= args.min_ov_tv)
        if not args.all_pairs:
            ok_mask &= (r_all <= args.max_ratio) & (z_all >= args.min_z) & (z_tv >= args.min_z_tv)
        if query_idx is not None:
            q_bool = np.zeros(n, dtype=bool)
            q_bool[query_idx] = True
            ok_mask &= (q_bool[:, None] | q_bool[None, :])
        if args.cross_group_only and group_ids is not None:
            ok_mask &= (group_ids[:, None] != group_ids[None, :])
        ok_mask = np.triu(ok_mask, k=1)

        ii, jj = np.where(ok_mask)
        leads: list[dict] = []
        for i, j in zip(ii.tolist(), jj.tolist()):
            a_id, b_id = (gids[i], gids[j]) if gids[i] < gids[j] else (gids[j], gids[i])
            leads.append(dict(
                a=a_id, b=b_id,
                group_a=rows[gid_to_i[a_id]].get(args.group_col, "") if args.group_col else "",
                group_b=rows[gid_to_i[b_id]].get(args.group_col, "") if args.group_col else "",
                ov_all=int(ov_all[i, j]),
                ov_tv=int(ov_tv[i, j]),
                r_all=round(float(r_all[i, j]), 5),
                r_tv=round(float(r_tv[i, j]), 5),
                z_all=round(float(z_all[i, j]), 3),
                z_tv=round(float(z_tv[i, j]), 3),
                identity_hold=int((a_id, b_id) in hold_pairs),
            ))
        leads.sort(key=lambda r: (-r["z_tv"], -r["z_all"], r["a"], r["b"]))
        n_leads = len(leads)
        write_tsv(
            args.out / "prescreen_leads.tsv", leads,
            ["a", "b", "group_a", "group_b", "ov_all", "ov_tv", "r_all", "r_tv", "z_all", "z_tv", "identity_hold"],
        )

        # Save compact reusable embedding for stage2_validate.py
        n_called = (G != 2).sum(axis=1, dtype=np.int32)
        n_called_tv = ((G != 2) & smap.tv[None, :]).sum(axis=1, dtype=np.int32)
        npz_payload = dict(
            genetic_id=np.asarray(gids, dtype=str),
            snp_sha256=np.asarray(digests["markers.snp"]),
            embedding=oof["embedding"],
            n_called=n_called,
            n_called_tv=n_called_tv,
            rank=np.asarray(cal_rows[0]["rank"], dtype=np.int32),
            seed=np.asarray(args.seed, dtype=np.int32),
            basis_profiles=np.asarray(basis_profiles, dtype=np.int32),
        )
        if args.save_ratio_matrix or n <= 2000:
            npz_payload["r_all"] = r_all.astype(np.float32)
        np.savez_compressed(args.out / "embedding.npz", **npz_payload)

    if args.audit_counts:
        write_tsv(args.out / "count_audit.tsv", audit, [
            "block", "left", "right", "markers", "sha256", "count_seconds", "hash_seconds",
        ])
    elapsed = round(monotonic() - t0, 2)
    manifest = [
        dict(key="panel.tsv_sha256", value=digests["panel.tsv"]),
        dict(key="markers.snp_sha256", value=digests["markers.snp"]),
        dict(key="panel.npz_sha256", value=digests["panel.npz"]),
        dict(key="profiles_screened", value=str(n)),
        dict(key="query_profiles", value=str(len(query_idx) if query_idx is not None else n)),
        dict(key="basis_mode", value=basis_mode),
        dict(key="basis_profiles", value=str(basis_profiles)),
        dict(key="autosomal_markers", value=str(m)),
        dict(key="duplicate_guard_markers", value=str(dup_markers)),
        dict(key="het_profiles", value=str(n_het)),
        dict(key="het_policy", value=args.het_policy),
        dict(key="duplicate_flags", value=str(len(dup_rows))),
        dict(key="duplicate_holds", value=str(sum(1 for r in dup_rows if r["status"] in ("hold", "sparse_hold")))),
        dict(key="prescreen_leads", value=str(n_leads)),
        dict(key="rank", value=str(args.rank)),
        dict(key="seed", value=str(args.seed)),
        dict(key="max_ratio", value=str(args.max_ratio)),
        dict(key="min_z", value=str(args.min_z)),
        dict(key="min_z_tv", value=str(args.min_z_tv)),
        dict(key="min_ov_all", value=str(args.min_ov_all)),
        dict(key="min_ov_tv", value=str(args.min_ov_tv)),
        dict(key="elapsed_seconds", value=str(elapsed)),
    ]
    if args.count_backend != "numpy" or args.audit_counts:
        manifest.append(dict(key="count_backend", value=args.count_backend))
    if args.count_backend != "numpy":
        manifest.append(dict(key="gpu_budget_bytes", value=str(counter.budget_bytes)))
        manifest.append(dict(key="gpu_workspace_bytes", value=str(counter.workspace_bytes)))
    write_tsv(args.out / "prescreen_manifest.tsv", manifest, ["key", "value"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

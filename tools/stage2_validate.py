#!/usr/bin/env python3
"""Stage-2 nearest-peer pseudo-haploid validation runner.

Runs the recurring pseudo-haploid deep-audit battery on nominated pairs from a
prepared Adaptive Kinship packed bundle (panel.tsv, markers.snp, panel.npz) and
an optional prescreen_global.py embedding.npz cache:

  1. Pair-specific nearest-k unrelated peer selection in the SVD mismatch
     embedding (enforcing coverage floors, generic --peer-exclude-col filters,
     --exclude-pairs, and mutual peer mismatch ratio >= --peer-min-ratio).
  2. Ungated 4-way (fwd/rev x all/tv) two-state pseudo-haploid IBD1 pHMM.
  3. 6-class substitution balance (C/T, A/G, A/C, A/T, C/G, G/T) genome-wide
     and on called tracts.
  4. Unrelated peer-null segment calibration (default 15 nearest peers:
     30 endpoint x peer + 105 peer x peer = 135 unrelated intervals per tract).
  5. Optional decoupled hooks (opt-in only, preserving standalone wheels):
       --with-pedigree-model   (uses adaptive_kinship.pedigree_model if installed)
       --with-genetic-kinship  (uses genetic_kinship pairwise ladder + optional --loco)

Requires only Python 3.10+ and NumPy in its default mode. Emits read-only
diagnostic tables with full peer provenance and no automated kinship verdicts.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from dataclasses import dataclass, field
import math
from pathlib import Path
import warnings
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

from .prescreen_global import (
    AutosomalMap,
    counting_backend,
    file_sha256,
    fit_oof_svd,
    load_packed_bundle,
    write_tsv,
)


SUB_CLASSES = ("C/T", "A/G", "A/C", "A/T", "C/G", "G/T")


@dataclass(frozen=True)
class _PairDegreeModel:
    """Minimal standalone pairwise pedigree model (unrelated or onlyAB_1..4) for Genetic Kinship."""
    name: str
    depth: int

    def parents(self) -> dict[str, tuple[str, ...]]:
        if self.depth == 0:
            return {"A": (), "B": (), "C": ()}
        chain = ["A", *(f"AB{k}" for k in range(1, self.depth)), "B"]
        ordered: dict[str, tuple[str, ...]] = {"A": (), "C": ()}
        for parent, child in zip(chain, chain[1:]):
            ordered[child] = (parent,)
        return ordered


PAIR_DEGREE_MODELS = (
    _PairDegreeModel("unrelated", 0),
    _PairDegreeModel("onlyAB_1", 1),
    _PairDegreeModel("onlyAB_2", 2),
    _PairDegreeModel("onlyAB_3", 3),
    _PairDegreeModel("onlyAB_4", 4),
)


def ungated_pair_phmm_4way(
    smap: AutosomalMap,
    sc_a: np.ndarray,
    sc_b: np.ndarray,
    ones: np.ndarray,
    zeros: np.ndarray,
    *,
    min_cm: float = 8.0,
    thin_cm: float = 0.02,
    r_enter: float = 0.002,
    r_exit: float = 0.04,
    min_ref_alleles: int = 10,
    e0_min: float = 0.05,
    e0_max: float = 0.50,
) -> list[tuple[int, float, float, float]]:
    """Ungated 4-way (fwd/rev x all/tv) two-state pseudo-haploid IBD1 pHMM (0.75 * e0 state)."""
    n_ref = ones + zeros
    af = ones / np.maximum(n_ref, 1)
    e0_full = 2.0 * af * (1.0 - af)
    valid_all = (
        (sc_a != 2) & (sc_b != 2)
        & (n_ref >= min_ref_alleles)
        & (e0_full >= e0_min) & (e0_full <= e0_max)
    )
    mis_full = sc_a != sc_b

    def run_dir(tv_only: bool, reverse: bool) -> list[tuple[int, float, float]]:
        mask = valid_all & smap.tv if tv_only else valid_all
        segs: list[tuple[int, float, float]] = []
        for c in range(1, 23):
            idx = np.flatnonzero(mask & (smap.chrom == c))
            if len(idx) < 40:
                continue
            if reverse:
                idx = idx[::-1]
            cm_c = smap.cm[idx]
            keep = [0]
            last_cm = float(cm_c[0])
            for pos in range(1, len(idx)):
                val = float(cm_c[pos])
                if abs(val - last_cm) >= thin_cm:
                    keep.append(pos)
                    last_cm = val
            idx = idx[keep]
            if len(idx) < 30:
                continue
            cm_v = smap.cm[idx]
            e0 = np.clip(e0_full[idx], e0_min, 0.499)
            e1 = 0.75 * e0
            y = mis_full[idx]
            ll0 = np.where(y, np.log(e0), np.log(1.0 - e0))
            ll1 = np.where(y, np.log(e1), np.log(1.0 - e1))
            m = len(idx)
            dp0 = np.empty(m, dtype=np.float64)
            dp1 = np.empty(m, dtype=np.float64)
            bp0 = np.zeros(m, dtype=np.int8)
            bp1 = np.zeros(m, dtype=np.int8)
            dp0[0] = ll0[0]
            dp1[0] = -4.0 + ll1[0]
            for t in range(1, m):
                d = max(1e-4, abs(float(cm_v[t] - cm_v[t - 1])))
                p01 = min(0.25, r_enter * d)
                p10 = min(0.25, r_exit * d)
                l00, l01 = math.log(1.0 - p01), math.log(p01)
                l10, l11 = math.log(p10), math.log(1.0 - p10)
                a0, a1 = dp0[t - 1] + l00, dp1[t - 1] + l10
                if a0 >= a1:
                    dp0[t], bp0[t] = a0 + ll0[t], 0
                else:
                    dp0[t], bp0[t] = a1 + ll0[t], 1
                b0, b1 = dp0[t - 1] + l01, dp1[t - 1] + l11
                if b0 >= b1:
                    dp1[t], bp1[t] = b0 + ll1[t], 0
                else:
                    dp1[t], bp1[t] = b1 + ll1[t], 1
            st = np.zeros(m, dtype=np.int8)
            st[-1] = 1 if dp1[-1] > dp0[-1] else 0
            for t in range(m - 1, 0, -1):
                st[t - 1] = bp1[t] if st[t] == 1 else bp0[t]
            t = 0
            while t < m:
                if st[t] == 1:
                    s = t
                    while t < m and st[t] == 1:
                        t += 1
                    c_lo = float(min(cm_v[s], cm_v[t - 1]))
                    c_hi = float(max(cm_v[s], cm_v[t - 1]))
                    if c_hi - c_lo >= min_cm:
                        segs.append((c, c_lo, c_hi))
                else:
                    t += 1
        return segs

    tracks = [
        run_dir(False, False),
        run_dir(True, False),
        run_dir(False, True),
        run_dir(True, True),
    ]
    by_chr = []
    for tr in tracks:
        d: dict[int, list[tuple[float, float]]] = defaultdict(list)
        for c, lo, hi in tr:
            d[c].append((lo, hi))
        by_chr.append(d)

    common: list[tuple[int, float, float, float]] = []
    for c in range(1, 23):
        cur = by_chr[0].get(c, [])
        if not cur:
            continue
        for nxt in by_chr[1:]:
            nl = nxt.get(c, [])
            merged = []
            for s1, e1 in cur:
                for s2, e2 in nl:
                    lo, hi = max(s1, s2), min(e1, e2)
                    if hi - lo >= min_cm:
                        merged.append((lo, hi))
            cur = merged
            if not cur:
                break
        for lo, hi in cur:
            common.append((c, round(lo, 2), round(hi, 2), round(hi - lo, 2)))
    common.sort(key=lambda x: (-x[3], x[0], x[1]))
    return common


def substitution_audit(
    a_id: str,
    b_id: str,
    ca: np.ndarray,
    cb: np.ndarray,
    ones: np.ndarray,
    zeros: np.ndarray,
    sub_classes: np.ndarray,
    region_mask: np.ndarray,
    region_label: str,
    *,
    min_ref_alleles: int = 14,
) -> list[dict]:
    """Mismatch rate and ref/alt excess across all 6 unordered substitution classes."""
    rows: list[dict] = []
    n_ref = ones + zeros
    valid_base = region_mask & (ca < 2) & (cb < 2) & (n_ref >= min_ref_alleles)
    for cls in SUB_CLASSES:
        m = valid_base & (sub_classes == cls)
        n = int(m.sum())
        if n == 0:
            continue
        xa = ca[m].astype(np.float64)
        xb = cb[m].astype(np.float64)
        f = ones[m].astype(np.float64) / n_ref[m].astype(np.float64)
        mis_obs = float((xa + xb - 2.0 * xa * xb).sum())
        mis_exp = float((2.0 * f * (1.0 - f)).sum())
        d00 = float(((1.0 - xa) * (1.0 - xb) - (1.0 - f) ** 2).sum())
        d11 = float((xa * xb - f ** 2).sum())
        rows.append(dict(
            a=a_id, b=b_id, region=region_label, sub_class=cls,
            is_tv=int(cls not in ("C/T", "A/G")),
            sites=n, mis_obs=round(mis_obs, 2), mis_exp=round(mis_exp, 2),
            ratio=round(mis_obs / mis_exp, 4) if mis_exp > 0 else "NA",
            d00=round(d00, 2), d11=round(d11, 2),
            both_alleles=int(d00 > 0 and d11 > 0),
        ))
    return rows


def segment_null_audit(
    a_id: str,
    b_id: str,
    smap: AutosomalMap,
    G: np.ndarray,
    sc_a: np.ndarray,
    sc_b: np.ndarray,
    ones: np.ndarray,
    zeros: np.ndarray,
    peer_idxs: list[int],
    chrom: int,
    s_cm: float,
    e_cm: float,
    *,
    null_peers: int = 15,
    min_ref_alleles: int = 10,
    e0_min: float = 0.05,
    e0_max: float = 0.50,
    source_tag: str = "4way_phmm",
) -> dict | None:
    """Compare pair (a, b) mismatch rate in [s_cm, e_cm] against endpoint x peer and peer x peer null intervals."""
    sm = (smap.chrom == chrom) & (smap.cm >= s_cm) & (smap.cm <= e_cm)
    if not sm.any():
        return None
    n_ref = ones[sm] + zeros[sm]
    af = ones[sm] / np.maximum(n_ref, 1)
    e0 = 2.0 * af * (1.0 - af)
    ok_ref = (n_ref >= min_ref_alleles) & (e0 >= e0_min) & (e0 <= e0_max)
    tv_m = smap.tv[sm]
    sa, sb = sc_a[sm], sc_b[sm]

    def pair_rat(u: np.ndarray, v: np.ndarray, tv_only: bool = False):
        m = ok_ref & (u != 2) & (v != 2)
        if tv_only:
            m = m & tv_m
        n = int(m.sum())
        exp = float(e0[m].sum())
        if n < 10 or exp <= 0.0:
            return None, n, 0, exp
        obs = int((u[m] != v[m]).sum())
        return obs / exp, n, obs, exp

    ra, na, obsa, expa = pair_rat(sa, sb, False)
    rt, nt, obst, expt = pair_rat(sa, sb, True)
    if ra is None:
        return None

    p_null = peer_idxs[:null_peers]
    Psub = G[p_null][:, sm]
    ep_all, ep_tv, pp_all, pp_tv = [], [], [], []
    for idx_p in range(len(p_null)):
        up = Psub[idx_p]
        for anchor in (sa, sb):
            r1, _, _, _ = pair_rat(anchor, up, False)
            r2, _, _, _ = pair_rat(anchor, up, True)
            if r1 is not None:
                ep_all.append(r1)
            if r2 is not None:
                ep_tv.append(r2)
    for i1 in range(len(p_null)):
        for i2 in range(i1 + 1, len(p_null)):
            r1, _, _, _ = pair_rat(Psub[i1], Psub[i2], False)
            r2, _, _, _ = pair_rat(Psub[i1], Psub[i2], True)
            if r1 is not None:
                pp_all.append(r1)
            if r2 is not None:
                pp_tv.append(r2)

    all_null_a = ep_all + pp_all
    all_null_t = ep_tv + pp_tv
    cs = substitution_audit(a_id, b_id, sc_a, sc_b, ones, zeros, smap.sub_class, sm, "seg",
                            min_ref_alleles=min_ref_alleles)
    n_both = sum(int(x["both_alleles"]) for x in cs)
    n_tv_both = sum(int(x["both_alleles"]) for x in cs if x["is_tv"] == 1)
    return dict(
        a=a_id, b=b_id, source=source_tag,
        chrom=chrom, start_cm=round(s_cm, 2), end_cm=round(e_cm, 2), length_cm=round(e_cm - s_cm, 2),
        start_bp=int(smap.bp[sm].min()), end_bp=int(smap.bp[sm].max()),
        all_sites=na, all_mis=obsa, all_exp=round(expa, 2), all_ratio=round(ra, 4),
        tv_sites=nt, tv_mis=obst, tv_exp=round(expt, 2),
        tv_ratio=round(rt, 4) if rt is not None else "NA",
        sub_both_6=n_both, sub_tv_both_4=n_tv_both,
        ep_all_med=round(float(np.median(ep_all)), 4) if ep_all else "NA",
        ep_all_min=round(float(np.min(ep_all)), 4) if ep_all else "NA",
        pp_all_med=round(float(np.median(pp_all)), 4) if pp_all else "NA",
        pp_all_min=round(float(np.min(pp_all)), 4) if pp_all else "NA",
        ep_tv_med=round(float(np.median(ep_tv)), 4) if ep_tv else "NA",
        ep_tv_min=round(float(np.min(ep_tv)), 4) if ep_tv else "NA",
        pp_tv_med=round(float(np.median(pp_tv)), 4) if pp_tv else "NA",
        pp_tv_min=round(float(np.min(pp_tv)), 4) if pp_tv else "NA",
        null_n_all=len(all_null_a),
        null_le_pair_all=sum(1 for v in all_null_a if v <= ra),
        null_n_tv=len(all_null_t),
        null_le_pair_tv=sum(1 for v in all_null_t if rt is not None and v <= rt) if rt is not None else "NA",
    )


def _pair_raw_ratio(G: np.ndarray, i: int, j: int, baseline_p0: float) -> float:
    """Fallback raw mismatch ratio relative to local panel median when r_all matrix is not cached."""
    gi, gj = G[i], G[j]
    ok = (gi != 2) & (gj != 2)
    n = int(ok.sum())
    if n < 100 or baseline_p0 <= 0:
        return 1.0
    return float((gi[ok] != gj[ok]).mean()) / baseline_p0


def select_nearest_peers(
    ia: int,
    ib: int,
    X_emb: np.ndarray,
    eligible_peers: np.ndarray,
    gids: list[str],
    excl_adj: dict[str, set[str]],
    *,
    k_peers: int = 30,
    min_ratio: float = 0.94,
    r_all: np.ndarray | None = None,
    G: np.ndarray | None = None,
    baseline_p0: float = 0.25,
) -> list[tuple[int, float, float, float]]:
    """Select up to k_peers nearest unrelated peers in SVD space with mutual ratio >= min_ratio."""
    X_elig = X_emb[eligible_peers]
    mid = 0.5 * (X_emb[ia] + X_emb[ib])
    d2 = np.sum((X_elig - mid[None, :]) ** 2, axis=1)
    order = np.argsort(d2)
    pa, pb = gids[ia], gids[ib]
    excl_names = {pa, pb} | excl_adj.get(pa, set()) | excl_adj.get(pb, set())

    def get_ratio(u: int, v: int) -> float:
        if r_all is not None:
            val = float(r_all[u, v])
            return val if math.isfinite(val) else 1.0
        assert G is not None
        return _pair_raw_ratio(G, u, v, baseline_p0)

    chosen: list[tuple[int, float, float, float]] = []
    chosen_ids: list[int] = []
    for pos in order.tolist():
        cand = int(eligible_peers[pos])
        cid = gids[cand]
        if cid in excl_names:
            continue
        ra = get_ratio(ia, cand)
        rb = get_ratio(ib, cand)
        if ra < min_ratio or rb < min_ratio:
            continue
        bad = False
        for prev in chosen_ids:
            if cid in excl_adj.get(gids[prev], ()) or get_ratio(prev, cand) < min_ratio:
                bad = True
                break
        if bad:
            continue
        chosen.append((cand, float(math.sqrt(max(float(d2[pos]), 0.0))), ra, rb))
        chosen_ids.append(cand)
        if len(chosen) >= k_peers:
            break
    return chosen


def _load_pairs_tsv(path: Path) -> list[tuple[str, str]]:
    with path.open(encoding="utf-8", newline="") as f:
        rd = csv.DictReader(f, delimiter="\t")
        if not rd.fieldnames:
            raise ValueError(f"Empty TSV: {path}")
        cols = set(rd.fieldnames)
        if {"a", "b"} <= cols:
            c1, c2 = "a", "b"
        elif {"id1", "id2"} <= cols:
            c1, c2 = "id1", "id2"
        else:
            raise ValueError(f"{path} must contain columns (a, b) or (id1, id2)")
        out = []
        for r in rd:
            a, b = r[c1].strip(), r[c2].strip()
            if a and b:
                out.append((a, b))
        return out


def _parse_window(spec: str) -> tuple[int, float, float]:
    """Parse CHROM:START_CM-END_CM."""
    try:
        c_part, span_part = spec.split(":", 1)
        lo_s, hi_s = span_part.split("-", 1)
        c, lo, hi = int(c_part), float(lo_s), float(hi_s)
    except ValueError as e:
        raise ValueError(f"Invalid --window {spec!r}; expected CHROM:START_CM-END_CM") from e
    if not (1 <= c <= 22 and 0.0 <= lo < hi):
        raise ValueError(f"Invalid --window bounds: {spec!r}")
    return c, lo, hi


def _score_genetic_kinship_pair(
    smap: AutosomalMap,
    calls_a: np.ndarray,
    calls_b: np.ndarray,
    dummy_c: np.ndarray,
    ones: np.ndarray,
    zeros: np.ndarray,
    eng,
    exclude: tuple[int, ...] = (),
) -> dict[str, tuple[int, dict[str, float]]]:
    from genetic_kinship.inference import Observations
    from genetic_kinship.markers import FIELDS, select
    from genetic_kinship.model import emissions, fit, probabilities, transitions

    data = dict(
        chrom=smap.chrom,
        cm=smap.cm,
        bp=smap.bp,
        ones=ones,
        zeros=zeros,
        calls=np.column_stack([calls_a, calls_b, dummy_c]),
        tv=smap.tv,
    )
    maps = select(data, exclude=exclude)
    out = {}
    for mode, idx in maps.items():
        if len(idx) == 0:
            out[mode] = (0, {"unrelated": 0.0})
            continue
        obs = Observations(*(data[k][idx] for k in FIELDS))
        mat = probabilities(obs.ones, obs.zeros)
        q = transitions(obs.chrom, obs.cm)
        odds = emissions(mat, obs.calls)
        scores = fit(eng, odds, q, PAIR_DEGREE_MODELS)
        out[mode] = (len(idx), scores)
    return out


@dataclass(frozen=True, kw_only=True)
class ValidationOptions:
    bundle: Path
    out: Path
    embedding: Path | None = None
    save_fit: bool = False
    workers: int = 1
    count_backend: str = "numpy"
    gpu_memory_mib: int | None = None
    pair_windows: Path | None = None
    pair: list[list[str]] = field(default_factory=list)
    pairs_tsv: Path | None = None
    max_pairs: int | None = None
    window: list[str] = field(default_factory=list)
    exclude_pairs: Path | None = None
    het_policy: str = "pseudo-haploid"
    include_nonprimary: bool = False
    no_region_exclusions: bool = False
    seed: int = 42
    rank: int = 25
    peer_ratios: str = "adjusted"
    peer_k: int = 30
    peer_min_snps: int = 200000
    peer_exclude_col: list[str] = field(default_factory=list)
    peer_min_ratio: float = 0.94
    null_peers: int = 15
    min_cm: float = 8.0
    thin_cm: float = 0.02
    r_enter: float = 0.002
    r_exit: float = 0.04
    with_pedigree_model: bool = False
    pm_cost_all: float = 10.0
    pm_cost_tv: float = 6.0
    with_genetic_kinship: bool = False
    loco: bool = False


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description=__doc__, argument_default=argparse.SUPPRESS)
    ap.add_argument("--bundle", type=Path, required=True,
                    help="Packed Adaptive Kinship bundle directory (panel.tsv, markers.snp, panel.npz)")
    ap.add_argument("--out", type=Path, required=True, help="Fresh output directory")
    ap.add_argument("--embedding", type=Path,
                    help="Optional embedding.npz from prescreen_global.py (computed on the fly if omitted)")
    ap.add_argument("--save-fit", action="store_true",
                    help="Save the on-demand population fit and full peer ratios for this exact bundle")
    ap.add_argument("--workers", type=int, help="Pair workers sharing one decoded bundle and fit")
    ap.add_argument("--count-backend", choices=("numpy", "cuda", "rocm"),
                    help="Counter for an on-demand fit")
    ap.add_argument("--gpu-memory-mib", type=int, help="Maximum GPU workspace for the fit")
    ap.add_argument("--pair-windows", type=Path,
                    help="Additional pair-specific audits (TSV with a, b, chrom, start_cm, end_cm)")
    ap.add_argument("--pair", nargs=2, action="append", metavar=("A", "B"),
                    help="Target pair of genetic_ids to validate (repeatable)")
    ap.add_argument("--pairs-tsv", type=Path,
                    help="TSV file of target pairs with columns (a, b) or (id1, id2)")
    ap.add_argument("--max-pairs", type=int, help="Optional cap on number of pairs loaded from --pairs-tsv")
    ap.add_argument("--window", action="append", metavar="CHROM:LO-HI",
                    help="Optional manual window in cM (e.g. 1:70.0-82.0) to audit alongside 4-way pHMM tracts")
    ap.add_argument("--exclude-pairs", type=Path,
                    help="Optional TSV of known related or held pairs (a, b or id1, id2) excluded from peer pools")
    ap.add_argument("--het-policy", choices=("pseudo-haploid", "missing", "reject"))
    ap.add_argument("--include-nonprimary", action="store_true")
    ap.add_argument("--no-region-exclusions", action="store_true")
    ap.add_argument("--seed", type=int, help="Deterministic RNG seed (default: 42)")
    ap.add_argument("--rank", type=int, help="SVD rank when computing embedding on the fly")
    # Peer selection controls
    ap.add_argument("--peer-ratios", choices=("adjusted", "raw"),
                    help="Peer exclusion uses ancestry-adjusted ratios by default. Choose raw explicitly "
                         "to compare mismatch rates with a sampled panel median.")
    ap.add_argument("--peer-k", type=int, help="Target nearest unrelated peers per pair (default: 30)")
    ap.add_argument("--peer-min-snps", type=int,
                    help="Minimum called autosomal markers to enter peer pool (default: 200000)")
    ap.add_argument("--peer-exclude-col", action="append", metavar="COL=VAL",
                    help="Exclude rows matching COL=VAL in panel.tsv from peer pool (e.g. tv_only_guard=1)")
    ap.add_argument("--peer-min-ratio", type=float,
                    help="Min pairwise mismatch ratio vs endpoints and earlier peers (default: 0.94)")
    ap.add_argument("--null-peers", type=int,
                    help="Nearest peers used for unrelated segment null test (default: 15 -> 135 intervals)")
    # 4-way pHMM parameters
    ap.add_argument("--min-cm", type=float, help="Min 4-way tract length in cM (default: 8.0)")
    ap.add_argument("--thin-cm", type=float, help="Greedy thinning step in cM (default: 0.02)")
    ap.add_argument("--r-enter", type=float, help="pHMM enter rate per cM (default: 0.002)")
    ap.add_argument("--r-exit", type=float, help="pHMM exit rate per cM (default: 0.04)")
    # Optional decoupled toolkit hooks
    ap.add_argument("--with-pedigree-model", action="store_true",
                    help="Also evaluate adaptive_kinship.pedigree_model (all c10, tv c6) if installed")
    ap.add_argument("--pm-cost-all", type=float)
    ap.add_argument("--pm-cost-tv", type=float)
    ap.add_argument("--with-genetic-kinship", action="store_true",
                    help="Also evaluate genetic_kinship pairwise degree ladder (unrelated + onlyAB_1..4) if installed")
    ap.add_argument("--loco", action="store_true",
                    help="Run 22-chromosome LOCO jackknife on --with-genetic-kinship")
    return ap


def _targets(args):
    target_pairs: list[tuple[str, str]] = []
    seen_p: set[tuple[str, str]] = set()
    for a, b in args.pair:
        pk = (a, b) if a < b else (b, a)
        if pk not in seen_p:
            seen_p.add(pk)
            target_pairs.append(pk)
    if args.pairs_tsv:
        loaded = _load_pairs_tsv(args.pairs_tsv)
        if args.max_pairs is not None:
            loaded = loaded[: args.max_pairs]
        for a, b in loaded:
            pk = (a, b) if a < b else (b, a)
            if pk not in seen_p:
                seen_p.add(pk)
                target_pairs.append(pk)
    if not target_pairs:
        raise ValueError("Supply at least one target pair via --pair or --pairs-tsv")

    manual_windows = [_parse_window(w) for w in args.window]
    pair_windows = defaultdict(list)
    if args.pair_windows:
        with args.pair_windows.open(encoding="utf8", newline="") as stream:
            data = csv.DictReader(stream, delimiter="\t")
            if not {"a", "b", "chrom", "start_cm", "end_cm"} <= set(data.fieldnames or ()):
                raise ValueError("Invalid --pair-windows columns")
            for r in data:
                key = tuple(sorted((r["a"], r["b"])))
                if key not in seen_p:
                    raise ValueError("Window references a pair outside the requested targets")
                pair_windows[key].append(_parse_window(f"{r['chrom']}:{r['start_cm']}-{r['end_cm']}"))
    return target_pairs, manual_windows, pair_windows


def _population_fit(args, G, smap, gids, digests, legacy):
    """Use the same peer statistic for saved and newly computed fits."""
    n, m = G.shape
    # Load or compute SVD embedding
    fit_inputs = dict(panel_sha256=digests["panel.npz"], roster_sha256=digests["panel.tsv"],
                      het_policy=args.het_policy, seed=args.seed, exclude_regions=not args.no_region_exclusions,
                      primary_only=not args.include_nonprimary, rank=args.rank)
    r_all_mat: np.ndarray | None = None
    emb_sha = "computed_on_fly"
    if args.embedding:
        emb_sha = file_sha256(args.embedding)
        with np.load(args.embedding, allow_pickle=False) as z:
            if "stage2_fit" in z and any(k not in z or z[k].item() != v for k, v in fit_inputs.items()):
                raise ValueError("Different Stage-2 fit inputs or parameters")
            if "snp_sha256" not in z or str(z["snp_sha256"]) != digests["markers.snp"]:
                raise ValueError("embedding.npz snp_sha256 does not match bundle markers.snp")
            emb_gids = [str(x) for x in z["genetic_id"]]
            if emb_gids != gids:
                raise ValueError("embedding.npz genetic_id ordering does not match bundle panel.tsv")
            X_emb = np.array(z["embedding"], dtype=np.float32)
            if (X_emb.ndim != 2 or X_emb.shape[0] != n or not X_emb.shape[1]
                    or not np.isfinite(X_emb).all()):
                raise ValueError("Expected one finite embedding vector per profile")
            if args.peer_ratios == "adjusted":
                if "r_all" in z:
                    r_all_mat = np.asarray(z["r_all"], dtype=np.float32)
                    if r_all_mat.shape != (n, n):
                        raise ValueError("Expected a square r_all matrix in roster order")
                elif legacy:
                    warnings.warn("No r_all in embedding. Using raw mismatch ratios for legacy "
                                  "peer selection. Save adjusted ratios with --save-ratio-matrix.",
                                  RuntimeWarning, stacklevel=2)
                else:
                    raise ValueError("Missing adjusted peer ratios (r_all). Rerun prescreen_global "
                                     "with --save-ratio-matrix or explicitly select --peer-ratios raw.")
    else:
        with counting_backend(args.count_backend, args.gpu_memory_mib) as counter:
            oof = fit_oof_svd(G, smap, rank=args.rank, seed=args.seed, emb_seed=args.seed + 57,
                              min_ov_all=min(20_000, max(50, m // 4)),
                              min_ov_tv=min(4_000, max(20, int(smap.tv.sum()) // 4)), count_block=counter)
        X_emb = oof["embedding"]
        r_all_mat = oof["r_all"]
        del oof
        if args.save_fit:
            args.out.mkdir(parents=True, exist_ok=True)
            np.savez(args.out / "embedding.npz", stage2_fit=1, genetic_id=gids,
                     snp_sha256=digests["markers.snp"], embedding=X_emb, r_all=r_all_mat, **fit_inputs)
            emb_sha = file_sha256(args.out / "embedding.npz")

    if args.peer_ratios == "raw":
        r_all_mat = None
    baseline_p0 = 0.25
    if r_all_mat is None:
        rng_b = np.random.default_rng(args.seed + 303)
        samp = []
        for _ in range(min(400, n * (n - 1) // 2)):
            u, v = int(rng_b.integers(0, n)), int(rng_b.integers(0, n))
            if u == v:
                continue
            ok = (G[u] != 2) & (G[v] != 2)
            if int(ok.sum()) >= 100:
                samp.append(float((G[u, ok] != G[v, ok]).mean()))
        if samp:
            baseline_p0 = float(np.median(samp))
    return X_emb, r_all_mat, baseline_p0, emb_sha


def _eligible_peers(args, G, rows):
    # Filter eligible peer pool using strictly generic bundle criteria
    n_called = (G != 2).sum(axis=1)
    exclude_rules: list[tuple[str, str]] = []
    for spec in args.peer_exclude_col:
        if "=" not in spec:
            raise ValueError(f"Invalid --peer-exclude-col {spec!r}; expected COL=VAL")
        col, val = spec.split("=", 1)
        if col not in rows[0]:
            raise ValueError(f"Column {col!r} from --peer-exclude-col not found in panel.tsv")
        exclude_rules.append((col, val))

    elig_list = []
    for i, r in enumerate(rows):
        if int(n_called[i]) < args.peer_min_snps:
            continue
        if any(r.get(col, "") == val for col, val in exclude_rules):
            continue
        elig_list.append(i)
    if not elig_list:
        raise ValueError(
            f"Zero eligible peers after --peer-min-snps {args.peer_min_snps} and --peer-exclude-col filters"
        )
    eligible_peers = np.asarray(elig_list, dtype=np.int64)
    return n_called, eligible_peers


def main(argv: list[str] | None = None, *, load_bundle=None, legacy=False) -> int:
    options = vars(build_parser().parse_args(argv))
    return run(ValidationOptions(**options), load_bundle=load_bundle,
               _legacy_fallback=legacy and "peer_ratios" not in options)


def run(args: ValidationOptions, *, load_bundle=None, _legacy_fallback=False) -> int:
    """Validate nominated pairs against a shared population fit and unrelated peers."""
    if args.peer_ratios not in ("adjusted", "raw"):
        raise ValueError("Expected adjusted or raw peer ratios")
    if args.out.exists() and any(args.out.iterdir()):
        raise ValueError(f"Output directory {args.out} already exists and is non-empty")
    if args.loco and not args.with_genetic_kinship:
        raise ValueError("--loco requires --with-genetic-kinship")
    if args.workers < 1 or (args.save_fit and args.embedding):
        raise ValueError("Use positive --workers and only one of --embedding and --save-fit")
    if args.embedding and (args.count_backend != "numpy" or args.gpu_memory_mib is not None):
        raise ValueError("Counting options apply only when fitting an embedding")

    target_pairs, manual_windows, pair_windows = _targets(args)

    # Validate optional package imports upfront so failures happen fast
    pm_mod = None
    if args.with_pedigree_model:
        try:
            from adaptive_kinship import pedigree_model as pm_mod
        except ImportError as e:
            raise ImportError("--with-pedigree-model requires adaptive_kinship to be importable") from e
    gk_model_mod = None
    if args.with_genetic_kinship:
        try:
            from genetic_kinship import model as gk_model_mod
        except ImportError as e:
            raise ImportError("--with-genetic-kinship requires genetic_kinship to be importable") from e

    t0 = monotonic()
    rows, smap, G, digests, n_het = (load_bundle or load_packed_bundle)(
        args.bundle,
        het_policy=args.het_policy,
        seed=args.seed + 2000,
        exclude_regions=not args.no_region_exclusions,
        primary_only=not args.include_nonprimary,
    )
    n, m = G.shape
    gids = [r["genetic_id"] for r in rows]
    gid_to_i = {g: i for i, g in enumerate(gids)}

    for a, b in target_pairs:
        if a not in gid_to_i or b not in gid_to_i:
            raise ValueError(f"Unknown target pair member(s): {a}, {b}")
        if a == b:
            raise ValueError(f"Self-pair not allowed: {a}")

    excl_adj: dict[str, set[str]] = defaultdict(set)
    if args.exclude_pairs:
        for a, b in _load_pairs_tsv(args.exclude_pairs):
            excl_adj[a].add(b)
            excl_adj[b].add(a)

    X_emb, r_all_mat, baseline_p0, emb_sha = _population_fit(
        args, G, smap, gids, digests, _legacy_fallback)

    n_called, eligible_peers = _eligible_peers(args, G, rows)

    summary_rows: list[dict] = []
    tract_rows: list[dict] = []
    sub_rows: list[dict] = []
    peer_rows: list[dict] = []

    dummy_c = np.full(m, 2, dtype=np.uint8)
    full_mask = np.ones(m, dtype=bool)

    with TemporaryDirectory(prefix="stage2_val_") as td:
        td_p = Path(td)
        pm_dir = td_p / "pm"
        gk_dir = td_p / "gk"
        if pm_mod is not None:
            pm_dir.mkdir()
        if gk_model_mod is not None:
            gk_dir.mkdir()
        pm_lib = pm_mod.engine(pm_dir) if pm_mod is not None else None
        pm_grid = pm_mod.grid(smap) if pm_mod is not None else None
        gk_eng = gk_model_mod.engine(gk_dir) if gk_model_mod is not None else None

        def score_pair(target):
            a_id, b_id = target
            peer_rows, sub_rows, tract_rows = [], [], []
            ia, ib = gid_to_i[a_id], gid_to_i[b_id]
            selected = select_nearest_peers(
                ia, ib, X_emb, eligible_peers, gids, excl_adj,
                k_peers=args.peer_k, min_ratio=args.peer_min_ratio,
                r_all=r_all_mat, G=G, baseline_p0=baseline_p0,
            )
            peer_idxs = [p[0] for p in selected]
            for rk_i, (pi, dist, ra_p, rb_p) in enumerate(selected, 1):
                peer_rows.append(dict(
                    a=a_id, b=b_id, peer_rank=rk_i, peer_id=gids[pi],
                    svd_dist=round(dist, 5), n_called=int(n_called[pi]),
                    r_endpoint_a=round(ra_p, 4), r_endpoint_b=round(rb_p, 4),
                ))

            if peer_idxs:
                sub_ref = G[peer_idxs]
                ones = (sub_ref == 1).sum(axis=0, dtype=np.int16)
                zeros = (sub_ref == 0).sum(axis=0, dtype=np.int16)
            else:
                ones = np.zeros(m, dtype=np.int16)
                zeros = np.zeros(m, dtype=np.int16)

            sc_a, sc_b = G[ia], G[ib]
            common = ungated_pair_phmm_4way(
                smap, sc_a, sc_b, ones, zeros,
                min_cm=args.min_cm, thin_cm=args.thin_cm,
                r_enter=args.r_enter, r_exit=args.r_exit,
            )
            longest = common[0][3] if common else 0.0
            tot_min = round(sum(x[3] for x in common), 2)
            tot12 = round(sum(x[3] for x in common if x[3] >= 12.0), 2)
            tracts_str = ";".join(f"chr{c}:{lo}-{hi}({ln}cM)" for c, lo, hi, ln in common[:8]) or "none"

            gs = substitution_audit(a_id, b_id, sc_a, sc_b, ones, zeros, smap.sub_class, full_mask, "genome")
            sub_rows.extend(gs)
            g_rats = [float(x["ratio"]) for x in gs if x["ratio"] != "NA"]
            g_med = round(float(np.median(g_rats)), 4) if g_rats else "NA"
            g_both = sum(int(x["both_alleles"]) for x in gs)

            common_both = 0
            if common:
                cmask = np.zeros(m, dtype=bool)
                for c, lo, hi, _ in common:
                    cmask |= (smap.chrom == c) & (smap.cm >= lo) & (smap.cm <= hi)
                cs = substitution_audit(a_id, b_id, sc_a, sc_b, ones, zeros, smap.sub_class, cmask, "common_4way")
                sub_rows.extend(cs)
                common_both = sum(int(x["both_alleles"]) for x in cs)

            zero_null_all = 0
            zero_null_tv = 0
            for c, lo, hi, _ in common:
                st = segment_null_audit(
                    a_id, b_id, smap, G, sc_a, sc_b, ones, zeros, peer_idxs, c, lo, hi,
                    null_peers=args.null_peers, source_tag="4way_phmm",
                )
                if st is not None:
                    tract_rows.append(st)
                    if st["null_n_all"] > 0 and st["null_le_pair_all"] == 0:
                        zero_null_all += 1
                    if st["null_n_tv"] > 0 and st["null_le_pair_tv"] == 0:
                        zero_null_tv += 1

            for c, lo, hi in manual_windows + pair_windows.get(target, []):
                st = segment_null_audit(
                    a_id, b_id, smap, G, sc_a, sc_b, ones, zeros, peer_idxs, c, lo, hi,
                    null_peers=args.null_peers, source_tag="manual_window",
                )
                if st is not None:
                    tract_rows.append(st)

            ov_pair = int(((sc_a != 2) & (sc_b != 2)).sum())
            ov_pair_tv = int(((sc_a != 2) & (sc_b != 2) & smap.tv).sum())
            row = dict(
                a=a_id, b=b_id,
                peers_selected=len(peer_idxs),
                ov_all=ov_pair, ov_tv=ov_pair_tv,
                n_tracts_4way=len(common),
                longest_4way_cm=longest,
                total_4way_cm=tot_min,
                total_4way_12cm=tot12,
                zero_null_tracts_all=zero_null_all,
                zero_null_tracts_tv=zero_null_tv,
                genome_sub_median=g_med,
                genome_sub_both6=g_both,
                common_4way_sub_both6=common_both,
                tracts_4way=tracts_str,
            )

            if pm_mod is not None and pm_lib is not None and pm_grid is not None:
                try:
                    obs_a = pm_mod.observation(pm_lib, smap, pm_grid, (ones, zeros), sc_a, sc_b, tv=False, gap=args.thin_cm)
                    _, sa = pm_mod.infer(pm_lib, pm_grid, obs_a.score, args.pm_cost_all)
                    row["pm_all_total12"] = round(float(sa["total12"]), 2)
                    row["pm_all_max"] = round(float(sa["longest"]), 2)
                except ValueError:
                    row["pm_all_total12"] = "NA"
                    row["pm_all_max"] = "NA"
                try:
                    obs_t = pm_mod.observation(pm_lib, smap, pm_grid, (ones, zeros), sc_a, sc_b, tv=True, gap=args.thin_cm)
                    _, st_pm = pm_mod.infer(pm_lib, pm_grid, obs_t.score, args.pm_cost_tv)
                    row["pm_tv_total12"] = round(float(st_pm["total12"]), 2)
                    row["pm_tv_max"] = round(float(st_pm["longest"]), 2)
                except ValueError:
                    row["pm_tv_total12"] = "NA"
                    row["pm_tv_max"] = "NA"

            if gk_eng is not None:
                res_gk = _score_genetic_kinship_pair(smap, sc_a, sc_b, dummy_c, ones, zeros, gk_eng)
                n_all_gk, sc_all_gk = res_gk["all"]
                n_tv_gk, sc_tv_gk = res_gk["tv"]
                ba = max(sc_all_gk, key=sc_all_gk.get)
                bt = max(sc_tv_gk, key=sc_tv_gk.get)
                row["gk_all_sites"] = n_all_gk
                row["gk_best_all"] = ba
                row["gk_llr_all"] = round(float(sc_all_gk[ba]), 3)
                row["gk_tv_sites"] = n_tv_gk
                row["gk_best_tv"] = bt
                row["gk_llr_tv"] = round(float(sc_tv_gk[bt]), 3)
                if args.loco:
                    la_ok, lt_ok = 0, 0
                    for omit in range(1, 23):
                        r_o = _score_genetic_kinship_pair(
                            smap, sc_a, sc_b, dummy_c, ones, zeros, gk_eng, exclude=(omit,),
                        )
                        if max(r_o["all"][1], key=r_o["all"][1].get) == ba:
                            la_ok += 1
                        if max(r_o["tv"][1], key=r_o["tv"][1].get) == bt:
                            lt_ok += 1
                    row["loco_all"] = f"{la_ok}/22"
                    row["loco_tv"] = f"{lt_ok}/22"

            return row, peer_rows, sub_rows, tract_rows

        # map preserves input order regardless of completion order. Each worker
        # owns its scratch arrays and reads the same immutable reference data.
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            results = map(score_pair, target_pairs) if args.workers == 1 else pool.map(score_pair, target_pairs)
            for row, peers, substitutions, tracts in results:
                summary_rows.append(row)
                peer_rows.extend(peers)
                sub_rows.extend(substitutions)
                tract_rows.extend(tracts)

    args.out.mkdir(parents=True, exist_ok=True)
    sum_fields = [
        "a", "b", "peers_selected", "ov_all", "ov_tv",
        "n_tracts_4way", "longest_4way_cm", "total_4way_cm", "total_4way_12cm",
        "zero_null_tracts_all", "zero_null_tracts_tv",
        "genome_sub_median", "genome_sub_both6", "common_4way_sub_both6", "tracts_4way",
    ]
    if args.with_pedigree_model:
        sum_fields += ["pm_all_total12", "pm_all_max", "pm_tv_total12", "pm_tv_max"]
    if args.with_genetic_kinship:
        sum_fields += ["gk_all_sites", "gk_best_all", "gk_llr_all", "gk_tv_sites", "gk_best_tv", "gk_llr_tv"]
        if args.loco:
            sum_fields += ["loco_all", "loco_tv"]

    write_tsv(args.out / "validation_summary.tsv", summary_rows, sum_fields)
    write_tsv(
        args.out / "tracts.tsv", tract_rows,
        [
            "a", "b", "source", "chrom", "start_cm", "end_cm", "length_cm", "start_bp", "end_bp",
            "all_sites", "all_mis", "all_exp", "all_ratio", "tv_sites", "tv_mis", "tv_exp", "tv_ratio",
            "sub_both_6", "sub_tv_both_4",
            "ep_all_med", "ep_all_min", "pp_all_med", "pp_all_min",
            "ep_tv_med", "ep_tv_min", "pp_tv_med", "pp_tv_min",
            "null_n_all", "null_le_pair_all", "null_n_tv", "null_le_pair_tv",
        ],
    )
    write_tsv(
        args.out / "substitutions.tsv", sub_rows,
        ["a", "b", "region", "sub_class", "is_tv", "sites", "mis_obs", "mis_exp", "ratio", "d00", "d11", "both_alleles"],
    )
    write_tsv(
        args.out / "peers.tsv", peer_rows,
        ["a", "b", "peer_rank", "peer_id", "svd_dist", "n_called", "r_endpoint_a", "r_endpoint_b"],
    )

    elapsed = round(monotonic() - t0, 2)
    manifest = [
        dict(key="panel.tsv_sha256", value=digests["panel.tsv"]),
        dict(key="markers.snp_sha256", value=digests["markers.snp"]),
        dict(key="panel.npz_sha256", value=digests["panel.npz"]),
        dict(key="embedding_sha256", value=emb_sha),
        dict(key="pairs_validated", value=str(len(target_pairs))),
        dict(key="eligible_peer_pool", value=str(len(eligible_peers))),
        dict(key="peer_ratios", value="raw" if r_all_mat is None else "adjusted"),
        dict(key="peer_k", value=str(args.peer_k)),
        dict(key="peer_min_snps", value=str(args.peer_min_snps)),
        dict(key="peer_min_ratio", value=str(args.peer_min_ratio)),
        dict(key="null_peers", value=str(args.null_peers)),
        dict(key="min_cm", value=str(args.min_cm)),
        dict(key="thin_cm", value=str(args.thin_cm)),
        dict(key="r_enter", value=str(args.r_enter)),
        dict(key="r_exit", value=str(args.r_exit)),
        dict(key="with_pedigree_model", value=str(int(args.with_pedigree_model))),
        dict(key="with_genetic_kinship", value=str(int(args.with_genetic_kinship))),
        dict(key="loco", value=str(int(args.loco))),
        dict(key="het_profiles", value=str(n_het)),
        dict(key="seed", value=str(args.seed)),
        dict(key="elapsed_seconds", value=str(elapsed)),
    ]
    if args.workers != 1 or args.save_fit or args.count_backend != "numpy" or args.pair_windows:
        manifest.extend([dict(key="workers", value=str(args.workers)),
                         dict(key="count_backend", value="cached" if args.embedding else args.count_backend),
                         dict(key="pair_windows_sha256", value=file_sha256(args.pair_windows)
                              if args.pair_windows else "none")])
    write_tsv(args.out / "stage2_manifest.tsv", manifest, ["key", "value"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

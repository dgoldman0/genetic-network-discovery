"""Two-state pair model. Source and native kernel are fixed at extraction time."""
from __future__ import annotations

from collections.abc import Callable
import ctypes
from functools import partial
from pathlib import Path
import subprocess

import numpy as np

LD_THIN_CM_ALL = 0.035
LD_THIN_CM_TV = 0.035
STITCH_GAP_CM = 2.0


def compile_hmm(folder) -> ctypes.CDLL:
    c_path = Path(__file__).with_name("phmm_chr_v6.c")
    so_path = Path(folder) / "libphmm_chr_v6.so"
    subprocess.run(["gcc", "-O3", "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)], check=True)
    lib = ctypes.CDLL(str(so_path))
    lib.phmm_chr_hs.argtypes = [
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_float),
        ctypes.POINTER(ctypes.c_float),
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.POINTER(ctypes.c_float),
    ]
    lib.phmm_chr_hs.restype = ctypes.c_double
    lib.greedy_thin_cm.argtypes = [
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_double,
        ctypes.POINTER(ctypes.c_int),
    ]
    lib.greedy_thin_cm.restype = ctypes.c_int
    return lib


def alt_ref_k1(ga: np.ndarray, gb: np.ndarray, f: np.ndarray) -> tuple[float, float]:
    """Compute k1 independently from alt/alt (2,2) and ref/ref (0,0) excess sharing."""
    denom = float(np.sum(f * (1.0 - f)))
    if denom < 1e-6:
        return 0.0, 0.0
    k1_alt = 2.0 * (float(np.sum((ga == 2) & (gb == 2))) - float(np.sum(f * f))) / denom
    k1_ref = 2.0 * (float(np.sum((ga == 0) & (gb == 0))) - float(np.sum((1.0 - f) * (1.0 - f)))) / denom
    return k1_alt, k1_ref


def extract_stitched_tracts(
    c: int,
    mode: str,
    cm_c: np.ndarray,
    d_c: np.ndarray,
    ga_c: np.ndarray,
    gb_c: np.ndarray,
    f_c: np.ndarray,
    hs_c: np.ndarray,
    post1: np.ndarray,
    sc: float,
    min_cm: float,
    min_snps: int,
    min_llr: float,
    stitch_gap: float = STITCH_GAP_CM,
) -> list[dict]:
    n = cm_c.size
    raw_runs: list[tuple[int, int]] = []
    in_run = False
    rs = 0
    for k in range(n + 1):
        st = (post1[k] >= 0.50) if k < n else False
        if st and not in_run:
            in_run = True
            rs = k
        elif (not st) and in_run:
            in_run = False
            raw_runs.append((rs, k - 1))
    if not raw_runs:
        return []

    merged: list[tuple[int, int]] = [raw_runs[0]]
    for rs, re in raw_runs[1:]:
        prs, pre = merged[-1]
        if float(cm_c[rs] - cm_c[pre]) <= stitch_gap:
            merged[-1] = (prs, re)
        else:
            merged.append((rs, re))

    e0_v = np.clip(sc * hs_c.astype(np.float64), 0.005, 0.495)
    e1_v = 0.75 * e0_v
    tracts = []
    for rs, re in merged:
        length = float(cm_c[re] - cm_c[rs])
        ns = re - rs + 1
        if length < min_cm or ns < min_snps:
            continue
        seg_d = d_c[rs : re + 1].astype(np.float64)
        seg_e0 = e0_v[rs : re + 1]
        seg_e1 = e1_v[rs : re + 1]
        obs_r = float(seg_d.sum() / max(1e-6, seg_e0.sum()))
        t_llr = float(
            np.sum(
                seg_d * (np.log(seg_e1) - np.log(seg_e0))
                + (1.0 - seg_d) * (np.log(1.0 - seg_e1) - np.log(1.0 - seg_e0))
            )
        )
        mean_p1 = float(post1[rs : re + 1].mean())
        k1a, k1r = alt_ref_k1(ga_c[rs : re + 1], gb_c[rs : re + 1], f_c[rs : re + 1])
        if t_llr >= min_llr and mean_p1 >= 0.65:
            tracts.append({
                "mode": mode,
                "chrom": c,
                "start_cm": round(float(cm_c[rs]), 2),
                "end_cm": round(float(cm_c[re]), 2),
                "len_cm": round(length, 2),
                "n_snps": ns,
                "obs_R": round(obs_r, 4),
                "k1_alt": round(k1a, 3),
                "k1_ref": round(k1r, 3),
                "scale_bg": round(sc, 4),
                "tract_llr": round(t_llr, 2),
                "mean_post1": round(mean_p1, 4),
            })
    return tracts


def run_pair_hmm(
    lib: ctypes.CDLL,
    gi: np.ndarray,
    gj: np.ndarray,
    chr_slices: list[tuple[int, int, int]],
    cm_arr: np.ndarray,
    f_arr: np.ndarray,
    hs_arr: np.ndarray | Callable,
    is_tv: np.ndarray,
    scale_all: float,
    scale_tv: float,
    ov_tv_total: int,
    lam01: float = 0.35,
    lam10: float = 3.5,
    pi1: float = 0.04,
    *,
    thin: Callable | None = None,
) -> tuple[dict, list[dict]]:
    # Coverage-adaptive TV tract SNP minimum (keeps >=14 for high cov, relaxes down to 6 for ultra-low cov)
    min_snps_tv = max(6, min(14, int(ov_tv_total // 400)))
    res = {}
    all_tracts = []

    # Genome-wide alt/ref k1 on all & TV
    m_all = (gi != 3) & (gj != 3)
    k1a_gw_all, k1r_gw_all = alt_ref_k1(gi[m_all], gj[m_all], f_arr[m_all])
    m_tv = m_all & is_tv
    k1a_gw_tv, k1r_gw_tv = alt_ref_k1(gi[m_tv], gj[m_tv], f_arr[m_tv])
    res["k1_alt_gw_all"] = round(k1a_gw_all, 4)
    res["k1_ref_gw_all"] = round(k1r_gw_all, 4)
    res["k1_alt_gw_tv"] = round(k1a_gw_tv, 4)
    res["k1_ref_gw_tv"] = round(k1r_gw_tv, 4)

    for mode, tv_only, sc, thin_cm, min_cm, min_snps, min_llr in [
        ("all", False, scale_all, LD_THIN_CM_ALL, 12.0, 30, 5.0),
        ("tv", True, scale_tv, LD_THIN_CM_TV, 12.0, min_snps_tv, 3.0),
    ]:
        total_llr = 0.0
        total_ibd_cm = 0.0
        max_tract_cm = 0.0
        n_tracts = 0
        n_tracts_20 = 0
        post_ibd_cm = 0.0
        chr_ibd_fracs = []
        tracts_mode = []
        # Accumulate pooled alt/ref k1 across called tracts
        tr_ga, tr_gb, tr_f = [], [], []

        for c, s, e in chr_slices:
            a = gi[s:e]
            b = gj[s:e]
            mask = (a != 3) & (b != 3)
            if tv_only:
                mask &= is_tv[s:e]
            idx = np.flatnonzero(mask)
            n0 = int(idx.size)
            if n0 < 15:
                continue
            cm_full = np.ascontiguousarray(cm_arr[s:e][idx], dtype=np.float64)
            keep_buf = np.empty(n0, dtype=np.int32)
            choose = lib.greedy_thin_cm if thin is None else partial(thin, mode, c)
            n = int(
                choose(
                    n0,
                    cm_full.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    float(thin_cm),
                    keep_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                )
            )
            if not 0 <= n <= n0:
                raise ValueError("Invalid thinning count")
            if n < 15:
                continue
            kidx = idx[keep_buf[:n]]
            cm_c = np.ascontiguousarray(cm_arr[s:e][kidx], dtype=np.float64)
            f_c = f_arr[s:e][kidx]
            expected = hs_arr(mode, c, s, e, kidx) if callable(hs_arr) else hs_arr[s:e][kidx]
            hs_c = np.ascontiguousarray(expected, dtype=np.float32)
            if hs_c.shape != (n,):
                raise ValueError("Expected one value per selected marker")
            ga_c = a[kidx]
            gb_c = b[kidx]
            xa = ga_c.astype(np.float32) * 0.5
            xb = gb_c.astype(np.float32) * 0.5
            d_c = np.ascontiguousarray(xa + xb - 2.0 * xa * xb, dtype=np.float32)

            post1 = np.empty(n, dtype=np.float32)
            llr_c = float(
                lib.phmm_chr_hs(
                    n,
                    cm_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    d_c.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
                    hs_c.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
                    float(sc),
                    float(lam01),
                    float(lam10),
                    float(pi1),
                    post1.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
                )
            )
            total_llr += llr_c
            if n > 1:
                dcm = np.diff(cm_c)
                chr_len = float(cm_c[-1] - cm_c[0])
                p_mid = 0.5 * (post1[:-1] + post1[1:])
                p_cm = float(np.sum(dcm * p_mid))
                post_ibd_cm += p_cm
                if chr_len >= 20.0:
                    chr_ibd_fracs.append(p_cm / chr_len)

            trs = extract_stitched_tracts(
                c, mode, cm_c, d_c, ga_c, gb_c, f_c, hs_c, post1, sc, min_cm, min_snps, min_llr
            )
            for tr in trs:
                n_tracts += 1
                if tr["len_cm"] >= 20.0:
                    n_tracts_20 += 1
                total_ibd_cm += tr["len_cm"]
                if tr["len_cm"] > max_tract_cm:
                    max_tract_cm = tr["len_cm"]
                tracts_mode.append(tr)
                in_tr = (cm_c >= tr["start_cm"] - 1e-6) & (cm_c <= tr["end_cm"] + 1e-6)
                tr_ga.append(ga_c[in_tr])
                tr_gb.append(gb_c[in_tr])
                tr_f.append(f_c[in_tr])

        if tr_ga:
            tk1a, tk1r = alt_ref_k1(np.concatenate(tr_ga), np.concatenate(tr_gb), np.concatenate(tr_f))
        else:
            tk1a, tk1r = 0.0, 0.0

        res[f"llr_{mode}"] = round(total_llr, 2)
        res[f"ibd_cm_{mode}"] = round(total_ibd_cm, 2)
        res[f"post_cm_{mode}"] = round(post_ibd_cm, 2)
        res[f"max_tract_{mode}"] = round(max_tract_cm, 2)
        res[f"n_tracts_{mode}"] = n_tracts
        res[f"n_tracts20_{mode}"] = n_tracts_20
        res[f"tract_k1_alt_{mode}"] = round(tk1a, 3)
        res[f"tract_k1_ref_{mode}"] = round(tk1r, 3)
        if mode == "all":
            res["min_chr_post1"] = round(min(chr_ibd_fracs), 4) if chr_ibd_fracs else 0.0
            res["max_chr_post1"] = round(max(chr_ibd_fracs), 4) if chr_ibd_fracs else 0.0
            res["n_chr_hi_post1"] = sum(1 for x in chr_ibd_fracs if x >= 0.35)
            res["n_chr_lo_post1"] = sum(1 for x in chr_ibd_fracs if x <= 0.10)
        all_tracts.extend(tracts_mode)
    return res, all_tracts

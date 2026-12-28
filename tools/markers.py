"""Read one marker order for population screening and allele-specific locus scans."""
from dataclasses import dataclass
from pathlib import Path

import numpy as np


@dataclass(frozen=True)
class AutosomalMap:
    idx: np.ndarray        # original 0-based marker indices in markers.snp
    chrom: np.ndarray      # int32 autosomes 1..22
    cm: np.ndarray         # float64 genetic position in cM
    bp: np.ndarray         # int32 physical position
    tv: np.ndarray         # bool transversion indicator
    sub_class: np.ndarray  # Unicode 3-char unordered allele class ("C/T", "A/G", ...)
    total_markers: int     # total lines in markers.snp


@dataclass(frozen=True)
class AllelicAutosomalMap:
    idx: np.ndarray        # 0-based indices into markers.snp / packed_mat
    chrom: np.ndarray      # int32 autosomes 1..22
    cm: np.ndarray         # float64 genetic position in cM
    bp: np.ndarray         # int32 physical position
    a1: np.ndarray         # Unicode 1-char A1 allele (dosage allele in panel.npz)
    a2: np.ndarray         # Unicode 1-char A2 allele
    tv: np.ndarray         # bool transversion indicator
    total_markers: int     # total lines in markers.snp


def load_autosomal_map(snp_path: Path, exclude_regions: bool = True) -> AutosomalMap:
    return _read_map(snp_path, exclude_regions, allelic=False)


def load_allelic_map(snp_path: Path, *, exclude_regions: bool = True) -> AllelicAutosomalMap:
    return _read_map(snp_path, exclude_regions, allelic=True)


def _read_map(snp_path, exclude_regions, *, allelic):
    """Keep original column indices even when chromosomes or invalid alleles are filtered."""
    idx_l, chrom_l, cm_raw_l, bp_l, tv_l = [], [], [], [], []
    cls_l, a1_l, a2_l = [], [], []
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
            if allelic:
                a1_l.append(a)
                a2_l.append(b)
            else:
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
    shared = dict(idx=np.asarray(idx_l, dtype=np.int64), chrom=chrom, cm=cm_arr,
                  bp=np.asarray(bp_l, dtype=np.int32), tv=np.asarray(tv_l, dtype=bool),
                  total_markers=total)
    if allelic:
        return AllelicAutosomalMap(**shared, a1=np.asarray(a1_l, dtype="<U1"),
                                    a2=np.asarray(a2_l, dtype="<U1"))
    return AutosomalMap(**shared, sub_class=np.asarray(cls_l, dtype="<U3"))

#!/usr/bin/env python3
"""Experimental diploid consensus-template haplotype scanner and audit battery.

Builds forced-allele consensus templates from diploid carrier genotypes across
curated shared single-copy loci, scans a target Adaptive Kinship packed bundle
(panel.tsv, markers.snp, panel.npz) on alternating disjoint physical blocks,
and evaluates every passing hit with a four-part diagnostic audit:

  1. Disjoint alternating physical-block replication (--block-bp, default 250 kb)
     with standardized excess-agreement z-scores on all SNPs and transversions.
  2. Per-carrier diploid opposite-homozygote (OH) ratios inside the locus versus
     same-chromosome flanking background (--oh-pad-bp, default 5 Mb), reporting
     both best- and worst-carrier all-SNP and transversion ratios.
  3. Non-overlapping sub-bin continuity (--bin-cm, default 2 cM) and continuous
     two-state IBD1 forward-backward HMM posterior spans against every defining
     carrier across [start_cm - flank, end_cm + flank].
  4. Whole-collection rank-specificity benchmarking across all non-member
     profiles in the target bundle to distinguish lineage-specific tracts from
     widespread ancient background haplotype blocks.

Requires only Python 3.10+ and NumPy in its default mode (reading diploid
carriers from a bundle packed via pack_panel.py --het-policy keep, or directly
from --bundle when diploid calls are retained). Passing --diploid-h5-dir lazily
imports h5py to read GLIMPSE2/ancIBD per-chromosome HDF5 files with strict
(chrom, bp, REF, ALT) polarity harmonization and homozygote concordance checks.

Emits read-only diagnostic tables only; makes no automated kinship promotions.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import math
from pathlib import Path
import re
import sys
from time import monotonic

import numpy as np

TOOLS_DIR = Path(__file__).resolve().parent
if str(TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(TOOLS_DIR))

from prescreen_global import file_sha256, load_id_file, write_tsv  # noqa: E402


LUT_2BIT = (
    (np.arange(256, dtype=np.uint8)[:, None] >> np.array([6, 4, 2, 0], dtype=np.uint8)) & 3
).astype(np.uint8)
VALID_BASES = {"A", "C", "G", "T"}
LOCUS_SPEC_RE = re.compile(
    r"^(?P<id>[^:]+):(?:chr)?(?P<chrom>\d+):(?P<start>[0-9]+(?:\.[0-9]+)?)-(?P<end>[0-9]+(?:\.[0-9]+)?)(?P<unit>bp|cm):(?P<members>.+)$",
    re.IGNORECASE,
)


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


@dataclass(frozen=True)
class LocusSpec:
    locus_id: str
    source: str
    chrom: int
    start_bp: int
    end_bp: int
    start_cm: float
    end_cm: float
    members: tuple[str, ...]
    locus_date: float | None = None

    @property
    def length_cm(self) -> float:
        return max(0.0, self.end_cm - self.start_cm)


@dataclass(frozen=True)
class PackedBundleMeta:
    rows: list[dict[str, str]]
    keep_idx: np.ndarray
    gids: list[str]
    id_to_pos: dict[str, int]
    smap: AllelicAutosomalMap
    packed_mat: np.ndarray
    digests: dict[str, str]
    fieldnames: list[str]


def load_allelic_map(snp_path: Path, *, exclude_regions: bool = True) -> AllelicAutosomalMap:
    """Parse EIGENSTRAT .snp into sorted autosomes 1..22 retaining A1/A2 alleles."""
    idx_l, chrom_l, cm_l, bp_l, a1_l, a2_l, tv_l = [], [], [], [], [], [], []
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
            a1, a2 = parts[4].upper(), parts[5].upper()
            if not 1 <= c <= 22:
                continue
            if exclude_regions and (
                (c == 6 and 25_000_000 <= bp <= 35_000_000)
                or (c == 8 and 7_000_000 <= bp <= 13_000_000)
            ):
                continue
            if a1 not in VALID_BASES or a2 not in VALID_BASES or a1 == a2:
                continue
            idx_l.append(total - 1)
            chrom_l.append(c)
            cm_l.append(gpos)
            bp_l.append(bp)
            a1_l.append(a1)
            a2_l.append(a2)
            pair = f"{a1}/{a2}" if a1 < a2 else f"{a2}/{a1}"
            tv_l.append(pair not in ("A/G", "C/T"))

    if not idx_l:
        raise ValueError(f"No valid biallelic autosomal markers found in {snp_path}")
    chrom = np.asarray(chrom_l, dtype=np.int32)
    if np.any(np.diff(chrom) < 0):
        raise ValueError(f"{snp_path} must be sorted by chromosome")
    cm_arr = np.asarray(cm_l, dtype=np.float64)
    if not np.isfinite(cm_arr).all():
        raise ValueError(f"{snp_path} contains non-finite genetic positions")
    if float(cm_arr.max()) <= 10.0:
        cm_arr = cm_arr * 100.0
    return AllelicAutosomalMap(
        idx=np.asarray(idx_l, dtype=np.int64),
        chrom=chrom,
        cm=cm_arr,
        bp=np.asarray(bp_l, dtype=np.int32),
        a1=np.asarray(a1_l, dtype="<U1"),
        a2=np.asarray(a2_l, dtype="<U1"),
        tv=np.asarray(tv_l, dtype=bool),
        total_markers=total,
    )


def open_packed_bundle(
    bundle_dir: Path,
    *,
    exclude_regions: bool = True,
    primary_only: bool = True,
) -> PackedBundleMeta:
    """Open and verify a packed Adaptive Kinship bundle without unpacking all sites."""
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
        fieldnames = list(reader.fieldnames)
        all_rows = list(reader)
    if not all_rows:
        raise ValueError(f"Empty panel.tsv in {bundle_dir}")

    smap = load_allelic_map(snp_p, exclude_regions=exclude_regions)
    expected_bytes = (smap.total_markers + 3) // 4

    with np.load(npz_p, allow_pickle=False) as z:
        if "snp_sha256" in z and str(z["snp_sha256"]) != digests["markers.snp"]:
            raise ValueError(
                f"snp_sha256 mismatch in {npz_p}: {z['snp_sha256']} != {digests['markers.snp']}"
            )
        gids_all = [str(x) for x in z["genetic_id"]]
        packed = np.ascontiguousarray(z["packed_mat"])
    if packed.ndim != 2 or packed.dtype != np.uint8:
        raise ValueError(f"Expected 2D uint8 packed_mat, got shape={packed.shape} dtype={packed.dtype}")
    if packed.shape[1] != expected_bytes:
        raise ValueError(
            f"packed_mat width ({packed.shape[1]}) != expected bytes for {smap.total_markers} markers ({expected_bytes})"
        )
    if [r["genetic_id"] for r in all_rows] != gids_all:
        raise ValueError(f"panel.tsv genetic_id order does not match panel.npz in {bundle_dir}")

    if primary_only:
        keep_list = [i for i, r in enumerate(all_rows) if (r.get("role") or "PRIMARY").strip() == "PRIMARY"]
    else:
        keep_list = list(range(len(all_rows)))
    if not keep_list:
        raise ValueError(f"No rows selected from {bundle_dir}")

    keep_idx = np.asarray(keep_list, dtype=np.int32)
    rows = [all_rows[i] for i in keep_list]
    gids = [r["genetic_id"] for r in rows]
    id_to_pos = {g: i for i, g in enumerate(gids)}
    return PackedBundleMeta(
        rows=rows,
        keep_idx=keep_idx,
        gids=gids,
        id_to_pos=id_to_pos,
        smap=smap,
        packed_mat=packed,
        digests=digests,
        fieldnames=fieldnames,
    )


def unpack_subset(packed: np.ndarray, row_idx: np.ndarray, marker_idx: np.ndarray) -> np.ndarray:
    """Unpack 2-bit MSB-first genotypes for selected rows and marker indices into uint8 {0,1,2,3}."""
    if len(row_idx) == 0 or len(marker_idx) == 0:
        return np.empty((len(row_idx), len(marker_idx)), dtype=np.uint8)
    byte_idx = marker_idx >> 2
    shift = ((3 - (marker_idx & 3)) * 2).astype(np.uint8)
    return ((packed[row_idx[:, None], byte_idx[None, :]] >> shift[None, :]) & 3).astype(np.uint8)


def apply_target_het_policy(raw: np.ndarray, policy: str, rng: np.random.Generator) -> np.ndarray:
    """Apply optional heterozygote policy to unpacked target genotypes."""
    if policy == "fractional":
        return raw
    hets = raw == 1
    if not hets.any():
        return raw
    if policy == "reject":
        raise ValueError(
            f"Heterozygous calls detected in target bundle ({int(hets.sum())} calls); "
            "use --target-het-policy fractional, missing, or pseudo-haploid"
        )
    out = raw.copy()
    if policy == "missing":
        out[hets] = 3
    elif policy == "pseudo-haploid":
        out[hets] = (rng.integers(0, 2, size=int(hets.sum()), dtype=np.uint8) * 2).astype(np.uint8)
    else:
        raise ValueError(f"Unknown target het policy: {policy!r}")
    return out


def compute_chrom_af(
    packed: np.ndarray,
    ref_row_idx: np.ndarray,
    marker_idx: np.ndarray,
    *,
    min_calls: int = 10,
    chunk_size: int = 8192,
) -> np.ndarray:
    """Compute A1 allele frequency q in [0, 1] (NaN if < min_calls) over selected reference rows."""
    m = len(marker_idx)
    q = np.full(m, np.nan, dtype=np.float64)
    if len(ref_row_idx) == 0 or m == 0:
        return q
    for lo in range(0, m, chunk_size):
        hi = min(m, lo + chunk_size)
        blk = unpack_subset(packed, ref_row_idx, marker_idx[lo:hi])
        called = blk < 3
        n_called = called.sum(axis=0)
        dosage_sum = np.where(called, blk, 0).sum(axis=0, dtype=np.float64)
        ok = n_called >= min_calls
        q_blk = np.full(hi - lo, np.nan, dtype=np.float64)
        q_blk[ok] = dosage_sum[ok] / (2.0 * n_called[ok])
        q[lo:hi] = q_blk
    return q


def _parse_float_opt(val: str | None) -> float | None:
    if val is None:
        return None
    s = val.strip()
    if not s or s.lower() in ("na", "n/a", "nan", "none", ".."):
        return None
    v = float(s)
    return v if math.isfinite(v) else None


def _resolve_coordinates(
    smap: AllelicAutosomalMap,
    chrom: int,
    start_bp: int | None,
    end_bp: int | None,
    start_cm: float | None,
    end_cm: float | None,
    locus_id: str,
) -> tuple[int, int, float, float]:
    ch_mask = smap.chrom == chrom
    if not ch_mask.any():
        raise ValueError(f"Locus {locus_id}: chromosome {chrom} absent from markers.snp")
    bp_c = smap.bp[ch_mask]
    cm_c = smap.cm[ch_mask]

    if start_bp is not None and end_bp is not None:
        if start_bp >= end_bp:
            raise ValueError(f"Locus {locus_id}: start_bp ({start_bp}) >= end_bp ({end_bp})")
        if start_cm is None or end_cm is None:
            in_m = (bp_c >= start_bp) & (bp_c <= end_bp)
            if in_m.any():
                c0 = float(cm_c[in_m][0])
                c1 = float(cm_c[in_m][-1])
            else:
                order = np.argsort(bp_c)
                c0 = float(np.interp(start_bp, bp_c[order], cm_c[order]))
                c1 = float(np.interp(end_bp, bp_c[order], cm_c[order]))
            start_cm = c0 if start_cm is None else start_cm
            end_cm = c1 if end_cm is None else end_cm
    elif start_cm is not None and end_cm is not None:
        if start_cm >= end_cm:
            raise ValueError(f"Locus {locus_id}: start_cm ({start_cm}) >= end_cm ({end_cm})")
        in_m = (cm_c >= start_cm) & (cm_c <= end_cm)
        if in_m.any():
            b0 = int(bp_c[in_m][0])
            b1 = int(bp_c[in_m][-1])
        else:
            order = np.argsort(cm_c)
            b0 = int(round(float(np.interp(start_cm, cm_c[order], bp_c[order]))))
            b1 = int(round(float(np.interp(end_cm, cm_c[order], bp_c[order]))))
        start_bp, end_bp = b0, b1
    else:
        raise ValueError(
            f"Locus {locus_id}: supply both start_bp/end_bp or both start_cm/end_cm"
        )

    if start_bp >= end_bp or start_cm >= end_cm:
        raise ValueError(
            f"Locus {locus_id}: resolved invalid interval bp=[{start_bp},{end_bp}] cm=[{start_cm},{end_cm}]"
        )
    return int(start_bp), int(end_bp), float(start_cm), float(end_cm)


def parse_members_field(raw: str, locus_id: str) -> tuple[str, ...]:
    tokens = [t.strip() for t in re.split(r"[,;]", raw) if t.strip()]
    uniq = sorted(set(tokens))
    if len(uniq) < 2:
        raise ValueError(
            f"Locus {locus_id}: consensus template requires >= 2 distinct diploid carriers (got {uniq!r})"
        )
    return tuple(uniq)


def load_loci(
    smap: AllelicAutosomalMap,
    loci_tsv: Path | None,
    cli_specs: list[str],
    *,
    dedup_bp: int = 0,
) -> list[LocusSpec]:
    """Load and strictly validate locus definitions from TSV and/or CLI --locus specs."""
    loci: list[LocusSpec] = []
    seen_ids: set[str] = set()

    if loci_tsv is not None:
        if not loci_tsv.is_file():
            raise FileNotFoundError(f"Loci TSV not found: {loci_tsv}")
        with loci_tsv.open(encoding="utf-8", newline="") as f:
            reader = csv.DictReader(f, delimiter="\t")
            if not reader.fieldnames:
                raise ValueError(f"Empty loci TSV: {loci_tsv}")
            req = {"locus_id", "chrom", "members"}
            missing = req - set(reader.fieldnames)
            if missing:
                raise ValueError(f"{loci_tsv} missing required columns: {sorted(missing)}")
            for row_no, r in enumerate(reader, 2):
                lid = (r.get("locus_id") or "").strip()
                if not lid:
                    raise ValueError(f"{loci_tsv}:{row_no}: empty locus_id")
                if lid in seen_ids:
                    raise ValueError(f"{loci_tsv}:{row_no}: duplicate locus_id {lid!r}")
                seen_ids.add(lid)
                c_raw = (r.get("chrom") or "").strip().upper()
                if c_raw.startswith("CHR"):
                    c_raw = c_raw[3:]
                if not c_raw.isdigit() or not 1 <= int(c_raw) <= 22:
                    raise ValueError(f"{loci_tsv}:{row_no}: invalid autosome {r.get('chrom')!r}")
                chrom = int(c_raw)
                members = parse_members_field(r.get("members") or "", lid)
                s_bp_f = _parse_float_opt(r.get("start_bp"))
                e_bp_f = _parse_float_opt(r.get("end_bp"))
                s_bp = int(round(s_bp_f)) if s_bp_f is not None else None
                e_bp = int(round(e_bp_f)) if e_bp_f is not None else None
                s_cm = _parse_float_opt(r.get("start_cm"))
                e_cm = _parse_float_opt(r.get("end_cm"))
                b0, b1, c0, c1 = _resolve_coordinates(smap, chrom, s_bp, e_bp, s_cm, e_cm, lid)
                src = (r.get("source") or "tsv").strip() or "tsv"
                ldate = _parse_float_opt(r.get("locus_date"))
                loci.append(LocusSpec(lid, src, chrom, b0, b1, c0, c1, members, ldate))

    for spec in cli_specs:
        m = LOCUS_SPEC_RE.match(spec.strip())
        if not m:
            raise ValueError(
                f"Invalid --locus spec {spec!r}; expected ID:CHROM:START-END[bp|cm]:M1,M2[,...]"
            )
        lid = m.group("id").strip()
        if lid in seen_ids:
            raise ValueError(f"Duplicate locus_id {lid!r}")
        seen_ids.add(lid)
        chrom = int(m.group("chrom"))
        if not 1 <= chrom <= 22:
            raise ValueError(f"Locus {lid}: invalid autosome {chrom}")
        members = parse_members_field(m.group("members"), lid)
        unit = m.group("unit").lower()
        if unit == "bp":
            b0, b1, c0, c1 = _resolve_coordinates(
                smap, chrom, int(float(m.group("start"))), int(float(m.group("end"))), None, None, lid
            )
        else:
            b0, b1, c0, c1 = _resolve_coordinates(
                smap, chrom, None, None, float(m.group("start")), float(m.group("end")), lid
            )
        loci.append(LocusSpec(lid, "cli", chrom, b0, b1, c0, c1, members, None))

    if not loci:
        raise ValueError("No loci supplied; pass --loci TSV and/or --locus SPEC")

    if dedup_bp > 0:
        deduped: list[LocusSpec] = []
        seen_sig: set[tuple] = set()
        for loc in loci:
            sig = (loc.chrom, loc.members, loc.start_bp // dedup_bp, loc.end_bp // dedup_bp)
            if sig not in seen_sig:
                seen_sig.add(sig)
                deduped.append(loc)
        loci = deduped
    return loci


def load_id_aliases(path: Path | None) -> dict[str, str]:
    if path is None:
        return {}
    if not path.is_file():
        raise FileNotFoundError(f"Alias file not found: {path}")
    aliases: dict[str, str] = {}
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not reader.fieldnames or len(reader.fieldnames) < 2:
            raise ValueError(f"{path}: expected 2-column TSV (panel_id, diploid_id)")
        c0 = "panel_id" if "panel_id" in reader.fieldnames else reader.fieldnames[0]
        c1 = "diploid_id" if "diploid_id" in reader.fieldnames else reader.fieldnames[1]
        for row_no, r in enumerate(reader, 2):
            k = (r.get(c0) or "").strip()
            v = (r.get(c1) or "").strip()
            if not k or not v:
                raise ValueError(f"{path}:{row_no}: empty alias entry")
            if k in aliases and aliases[k] != v:
                raise ValueError(f"{path}:{row_no}: conflicting alias for {k!r}")
            aliases[k] = v
    return aliases


@dataclass(frozen=True)
class ChromDiploidData:
    chrom: int
    smap_pos: np.ndarray            # indices into target smap arrays (same chrom)
    carrier_to_row: dict[str, int]  # panel member_id -> row index in gt_a1
    gt_a1: np.ndarray               # (n_carriers, n_aligned) uint8 in {0, 1, 2, 3}


def _check_carrier_het_rates(
    by_chr: dict[int, ChromDiploidData],
    carriers: list[str],
    *,
    min_het_frac: float = 0.02,
    allow_no_het: bool = False,
) -> dict[str, float]:
    """Verify diploid carriers actually carry heterozygous calls (guard against pseudo-haploid misuse)."""
    het_counts: Counter = Counter()
    called_counts: Counter = Counter()
    for cdata in by_chr.values():
        for mid, r_i in cdata.carrier_to_row.items():
            vec = cdata.gt_a1[r_i]
            called_counts[mid] += int((vec < 3).sum())
            het_counts[mid] += int((vec == 1).sum())
    rates: dict[str, float] = {}
    for mid in carriers:
        n_c = called_counts[mid]
        rate = het_counts[mid] / n_c if n_c > 0 else 0.0
        rates[mid] = rate
        if not allow_no_het and (n_c == 0 or rate < min_het_frac):
            raise ValueError(
                f"Diploid carrier {mid!r} has heterozygote fraction {rate:.4f} ({het_counts[mid]}/{n_c}) "
                f"< {min_het_frac:.2f}. Pack diploid carriers with 'pack_panel.py --het-policy keep' "
                "or pass --allow-no-het-carriers if intentional."
            )
    return rates


def load_diploid_from_bundle(
    target_bundle: PackedBundleMeta,
    diploid_bundle: PackedBundleMeta,
    needed_chroms: list[int],
    carriers: list[str],
    aliases: dict[str, str],
    *,
    allow_no_het: bool = False,
) -> tuple[dict[int, ChromDiploidData], dict[str, float], list[dict]]:
    """Extract diploid carrier genotypes for needed chromosomes from a packed bundle."""
    if diploid_bundle.digests["markers.snp"] != target_bundle.digests["markers.snp"]:
        raise ValueError(
            "Diploid bundle markers.snp SHA-256 does not match target bundle markers.snp "
            f"({diploid_bundle.digests['markers.snp'][:12]} != {target_bundle.digests['markers.snp'][:12]}). "
            "Harmonize onto the same --target-snp with pack_panel.py first."
        )
    missing = [m for m in carriers if aliases.get(m, m) not in diploid_bundle.id_to_pos]
    if missing:
        raise ValueError(f"Diploid carriers missing from diploid bundle: {missing}")

    dip_rows = np.asarray(
        [diploid_bundle.keep_idx[diploid_bundle.id_to_pos[aliases.get(m, m)]] for m in carriers],
        dtype=np.int32,
    )
    carrier_to_row = {m: i for i, m in enumerate(carriers)}
    smap = target_bundle.smap
    by_chr: dict[int, ChromDiploidData] = {}
    for ch in needed_chroms:
        smap_pos = np.flatnonzero(smap.chrom == ch).astype(np.int32)
        gt = unpack_subset(diploid_bundle.packed_mat, dip_rows, smap.idx[smap_pos])
        by_chr[ch] = ChromDiploidData(chrom=ch, smap_pos=smap_pos, carrier_to_row=carrier_to_row, gt_a1=gt)

    het_rates = _check_carrier_het_rates(by_chr, carriers, allow_no_het=allow_no_het)
    polarity_rows: list[dict] = []
    if diploid_bundle is not target_bundle:
        polarity_rows = _audit_carrier_polarity(target_bundle, by_chr, carriers)
    return by_chr, het_rates, polarity_rows


def _audit_carrier_polarity(
    target_bundle: PackedBundleMeta,
    by_chr: dict[int, ChromDiploidData],
    carriers: list[str],
    *,
    min_concordance: float = 0.90,
    min_shared_hom: int = 200,
) -> list[dict]:
    """Check A1/A2 homozygote polarity agreement for carriers present in both diploid source and target bundle."""
    smap = target_bundle.smap
    audit_rows: list[dict] = []
    for ch, cdata in sorted(by_chr.items()):
        m_idx = smap.idx[cdata.smap_pos]
        for mid in carriers:
            if mid not in target_bundle.id_to_pos:
                continue
            t_row = target_bundle.keep_idx[target_bundle.id_to_pos[mid]]
            t_raw = unpack_subset(target_bundle.packed_mat, np.array([t_row], dtype=np.int32), m_idx)[0]
            d_gt = cdata.gt_a1[cdata.carrier_to_row[mid]]
            both_hom = ((d_gt == 0) | (d_gt == 2)) & ((t_raw == 0) | (t_raw == 2))
            n_hom = int(both_hom.sum())
            if n_hom == 0:
                continue
            conc = float((d_gt[both_hom] == t_raw[both_hom]).mean())
            audit_rows.append(dict(
                carrier=mid, chrom=ch, shared_hom=n_hom, concordance=round(conc, 5),
            ))
            if n_hom >= min_shared_hom and conc < min_concordance:
                raise ValueError(
                    f"Polarity mismatch for carrier {mid!r} on chr{ch}: homozygote concordance "
                    f"{conc:.4f} ({n_hom} sites) < {min_concordance:.2f}"
                )
    return audit_rows


def load_diploid_from_h5(
    target_bundle: PackedBundleMeta,
    h5_dir: Path,
    h5_pattern: str,
    needed_chroms: list[int],
    carriers: list[str],
    aliases: dict[str, str],
    *,
    min_gp: float = 0.99,
    allow_no_het: bool = False,
) -> tuple[dict[int, ChromDiploidData], dict[str, float], list[dict], dict[str, str]]:
    """Lazily import h5py and load GLIMPSE2/ancIBD per-chromosome HDF5 files harmonized to markers.snp."""
    try:
        import h5py  # type: ignore
    except ImportError as exc:
        raise RuntimeError(
            "--diploid-h5-dir requires h5py (not installed in this environment). "
            "Install h5py or convert diploid genotypes with pack_panel.py --het-policy keep."
        ) from exc

    if not 0.0 < min_gp <= 1.0:
        raise ValueError(f"--min-gp must lie in (0, 1], got {min_gp}")

    smap = target_bundle.smap
    by_chr: dict[int, ChromDiploidData] = {}
    h5_digests: dict[str, str] = {}
    carrier_to_row = {m: i for i, m in enumerate(carriers)}

    for ch in needed_chroms:
        h5_path = h5_dir / h5_pattern.format(chrom=ch)
        if not h5_path.is_file():
            raise FileNotFoundError(f"Missing HDF5 file for chromosome {ch}: {h5_path}")
        h5_digests[h5_path.name] = file_sha256(h5_path)

        # Build unique (bp) -> (smap_pos, a1, a2) lookup on this chromosome
        ch_smap_pos = np.flatnonzero(smap.chrom == ch).astype(np.int32)
        bp_lookup: dict[int, tuple[int, str, str] | None] = {}
        for sp in ch_smap_pos.tolist():
            b = int(smap.bp[sp])
            if b in bp_lookup:
                bp_lookup[b] = None  # drop duplicate physical positions conservatively
            else:
                bp_lookup[b] = (sp, str(smap.a1[sp]), str(smap.a2[sp]))

        with h5py.File(h5_path, "r") as f:
            samps = [s.decode("utf-8") if isinstance(s, bytes) else str(s) for s in f["samples"][:]]
            samp_map = {s: i for i, s in enumerate(samps)}
            missing = [m for m in carriers if aliases.get(m, m) not in samp_map]
            if missing:
                raise ValueError(f"{h5_path}: diploid carriers missing from HDF5 samples: {missing}")
            sel_samps = [samp_map[aliases.get(m, m)] for m in carriers]

            pos = f["variants/POS"][:].astype(np.int32)
            ref = [x.decode("utf-8").upper() if isinstance(x, bytes) else str(x).upper() for x in f["variants/REF"][:]]
            alt = [x.decode("utf-8").upper() if isinstance(x, bytes) else str(x).upper() for x in f["variants/ALT"][:]]

            bp_counts = Counter(pos.tolist())
            smap_pos_l, h5_idx_l, flip_l = [], [], []
            for hi, (bp_v, rv, av) in enumerate(zip(pos.tolist(), ref, alt)):
                if bp_counts[bp_v] != 1:
                    continue
                hit = bp_lookup.get(bp_v)
                if hit is None:
                    continue
                sp, a1, a2 = hit
                if (a1, a2) == (rv, av):
                    smap_pos_l.append(sp)
                    h5_idx_l.append(hi)
                    flip_l.append(True)
                elif (a1, a2) == (av, rv):
                    smap_pos_l.append(sp)
                    h5_idx_l.append(hi)
                    flip_l.append(False)

            if not h5_idx_l:
                raise ValueError(f"{h5_path}: zero variants aligned to markers.snp on chromosome {ch}")

            h5_idx = np.asarray(h5_idx_l, dtype=np.int32)
            flip = np.asarray(flip_l, dtype=bool)
            # Load GP for selected samples (read full GP or slice by sorted sample index)
            gp_ds = f["calldata/GP"]
            uniq_samps = sorted(set(sel_samps))
            uniq_pos = {s: i for i, s in enumerate(uniq_samps)}
            gp_sub = gp_ds[:, uniq_samps, :][h5_idx]  # (n_al, n_uniq, 3)
            remap = [uniq_pos[s] for s in sel_samps]
            gp_sub = gp_sub[:, remap, :]

        gt_alt = gp_sub.argmax(axis=2).astype(np.uint8)
        max_gp = gp_sub.max(axis=2)
        gt_a1 = np.where(flip[:, None], 2 - gt_alt, gt_alt).astype(np.uint8)
        gt_a1[max_gp < min_gp] = 3
        gt_a1 = np.ascontiguousarray(gt_a1.T)

        smap_pos_arr = np.asarray(smap_pos_l, dtype=np.int32)
        order = np.argsort(smap_pos_arr)
        by_chr[ch] = ChromDiploidData(
            chrom=ch,
            smap_pos=smap_pos_arr[order],
            carrier_to_row=carrier_to_row,
            gt_a1=np.ascontiguousarray(gt_a1[:, order]),
        )

    het_rates = _check_carrier_het_rates(by_chr, carriers, allow_no_het=allow_no_het)
    polarity_rows = _audit_carrier_polarity(target_bundle, by_chr, carriers)
    return by_chr, het_rates, polarity_rows, h5_digests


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


def resolve_subset_mask(
    rows: list[dict[str, str]],
    col_spec: str | None,
    ids_path: Path | None,
    label: str,
) -> np.ndarray | None:
    """Resolve a boolean mask over rows from either COL=VAL or an ID list/TSV."""
    if col_spec is not None and ids_path is not None:
        raise ValueError(f"Specify at most one of --{label}-col and --{label}-ids")
    if col_spec is not None:
        if "=" not in col_spec:
            raise ValueError(f"Invalid --{label}-col {col_spec!r}; expected COL=VAL")
        col, val = col_spec.split("=", 1)
        if not rows or col not in rows[0]:
            raise ValueError(f"Column {col!r} from --{label}-col not found in panel.tsv")
        return np.asarray([(r.get(col) or "").strip() == val for r in rows], dtype=bool)
    if ids_path is not None:
        id_set = set(load_id_file(ids_path))
        return np.asarray([r["genetic_id"] in id_set for r in rows], dtype=bool)
    return None


def run_scan(args: argparse.Namespace) -> int:
    t0 = monotonic()
    if args.diploid_bundle is not None and args.diploid_h5_dir is not None:
        raise ValueError("Specify at most one of --diploid-bundle and --diploid-h5-dir")
    if not 0.0 <= args.min_af < args.max_af <= 1.0:
        raise ValueError(f"Invalid AF bounds: [{args.min_af}, {args.max_af}]")
    if args.block_bp <= 0:
        raise ValueError("--block-bp must be positive")
    if args.bin_cm <= 0.0:
        raise ValueError("--bin-cm must be positive")

    target_bundle = open_packed_bundle(
        args.bundle,
        exclude_regions=not args.no_exclude_regions,
        primary_only=not args.include_non_primary,
    )
    smap = target_bundle.smap
    n_targets = len(target_bundle.gids)

    loci = load_loci(smap, args.loci, args.locus or [], dedup_bp=args.dedup_bp)
    needed_chroms = sorted({loc.chrom for loc in loci})
    all_carriers = sorted({m for loc in loci for m in loc.members})
    aliases = load_id_aliases(args.id_alias)

    # Resolve optional AF reference mask and control mask
    af_mask = resolve_subset_mask(target_bundle.rows, args.af_col, args.af_ids, "af")
    if af_mask is None:
        af_rows = target_bundle.keep_idx
    else:
        if int(af_mask.sum()) < args.min_af_calls:
            raise ValueError(
                f"AF reference subset has {int(af_mask.sum())} profiles (< --min-af-calls {args.min_af_calls})"
            )
        af_rows = target_bundle.keep_idx[af_mask]

    ctrl_mask = resolve_subset_mask(target_bundle.rows, args.control_col, args.control_ids, "control")
    if ctrl_mask is None:
        ctrl_mask = np.zeros(n_targets, dtype=bool)

    # Validate optional date column and extra metadata columns
    date_col = args.date_col
    if date_col is not None and date_col not in target_bundle.fieldnames:
        raise ValueError(f"--date-col {date_col!r} not found in target panel.tsv")
    if args.direction != "all" and date_col is None:
        raise ValueError("--direction other than 'all' requires --date-col")
    target_dates: list[float | None] = (
        [_parse_float_opt(r.get(date_col)) for r in target_bundle.rows]
        if date_col is not None
        else [None] * n_targets
    )
    meta_cols = [c.strip() for c in (args.meta_cols or "").split(",") if c.strip()]
    for mc in meta_cols:
        if mc not in target_bundle.fieldnames:
            raise ValueError(f"--meta-cols column {mc!r} not found in target panel.tsv")

    # Load diploid carriers
    h5_digests: dict[str, str] = {}
    dip_bundle_digests: dict[str, str] = {}
    dip_date_lookup: dict[str, float] = {}
    if args.diploid_h5_dir is not None:
        diploid_source = "h5_dir"
        dip_by_chr, het_rates, polarity_rows, h5_digests = load_diploid_from_h5(
            target_bundle,
            args.diploid_h5_dir,
            args.h5_pattern,
            needed_chroms,
            all_carriers,
            aliases,
            min_gp=args.min_gp,
            allow_no_het=args.allow_no_het_carriers,
        )
    elif args.diploid_bundle is not None:
        diploid_source = "diploid_bundle"
        dip_bundle = open_packed_bundle(
            args.diploid_bundle,
            exclude_regions=not args.no_exclude_regions,
            primary_only=False,
        )
        dip_bundle_digests = dip_bundle.digests
        if date_col is not None and date_col in dip_bundle.fieldnames:
            for dr in dip_bundle.rows:
                dv = _parse_float_opt(dr.get(date_col))
                if dv is not None:
                    dip_date_lookup[dr["genetic_id"]] = dv
        dip_by_chr, het_rates, polarity_rows = load_diploid_from_bundle(
            target_bundle,
            dip_bundle,
            needed_chroms,
            all_carriers,
            aliases,
            allow_no_het=args.allow_no_het_carriers,
        )
    else:
        diploid_source = "self_bundle"
        dip_by_chr, het_rates, polarity_rows = load_diploid_from_bundle(
            target_bundle,
            target_bundle,
            needed_chroms,
            all_carriers,
            aliases,
            allow_no_het=args.allow_no_het_carriers,
        )

    # Compute chromosome-level A1 allele frequencies lazily for needed chromosomes
    q_by_chr: dict[int, np.ndarray] = {}
    for ch in needed_chroms:
        cdata = dip_by_chr[ch]
        q_by_chr[ch] = compute_chrom_af(
            target_bundle.packed_mat,
            af_rows,
            smap.idx[cdata.smap_pos],
            min_calls=args.min_af_calls,
        )

    rng = np.random.default_rng(args.seed)
    loci_summary_rows: list[dict] = []
    hit_rows: list[dict] = []
    spec_rows: list[dict] = []

    # Cache a single chromosome's sliced byte slab of packed_mat at a time to avoid striding full RAM per locus
    cur_chr_cache: tuple[int, int, np.ndarray] | None = None

    def get_chr_slab(ch_num: int, m_idx_chr: np.ndarray) -> tuple[int, np.ndarray]:
        nonlocal cur_chr_cache
        if cur_chr_cache is not None and cur_chr_cache[0] == ch_num:
            return cur_chr_cache[1], cur_chr_cache[2]
        b_lo = int(m_idx_chr.min()) >> 2
        b_hi = (int(m_idx_chr.max()) >> 2) + 1
        slab = np.ascontiguousarray(target_bundle.packed_mat[target_bundle.keep_idx, b_lo:b_hi])
        cur_chr_cache = (ch_num, b_lo, slab)
        return b_lo, slab

    def unpack_chr_loci(b_lo: int, slab: np.ndarray, marker_idx: np.ndarray, row_pos: np.ndarray | None = None) -> np.ndarray:
        byte_idx = (marker_idx >> 2) - b_lo
        shift = ((3 - (marker_idx & 3)) * 2).astype(np.uint8)
        if row_pos is None:
            return ((slab[:, byte_idx] >> shift[None, :]) & 3).astype(np.uint8)
        return ((slab[row_pos[:, None], byte_idx[None, :]] >> shift[None, :]) & 3).astype(np.uint8)

    for loc in loci:
        ch = loc.chrom
        cdata = dip_by_chr[ch]
        sp = cdata.smap_pos
        bp_al = smap.bp[sp]
        cm_al = smap.cm[sp]
        tv_al = smap.tv[sp]
        m_idx_al = smap.idx[sp]
        q_al = q_by_chr[ch]

        in_loc = (
            (bp_al >= loc.start_bp)
            & (bp_al <= loc.end_bp)
            & np.isfinite(q_al)
            & (q_al >= args.min_af)
            & (q_al <= args.max_af)
        )
        loc_ix = np.flatnonzero(in_loc)
        n_poly = int(len(loc_ix))

        mem_rows = np.asarray([cdata.carrier_to_row[m] for m in loc.members], dtype=np.int32)
        if n_poly == 0:
            loci_summary_rows.append(dict(
                locus_id=loc.locus_id, source=loc.source, chrom=ch,
                start_bp=loc.start_bp, end_bp=loc.end_bp,
                start_cm=round(loc.start_cm, 4), end_cm=round(loc.end_cm, 4),
                length_cm=round(loc.length_cm, 3),
                members=",".join(loc.members), n_members=len(loc.members),
                n_poly_sites=0, d_joint=0, d_bad=0, d_forced=0,
                h_joint=0, h_bad=0, h_forced=0, template_ok=0,
                fail_reason="no_polymorphic_sites",
                control_hits=0, candidate_disc=0, candidate_both_pass=0,
                candidate_low_oh=0, candidate_borderline_oh=0, candidate_continuous=0,
            ))
            continue

        g_mem = cdata.gt_a1[mem_rows][:, loc_ix]
        allele, called_all, conflict = build_consensus_template(g_mem)

        disc_mask = ((bp_al[loc_ix] - loc.start_bp) // args.block_bp) % 2 == 0
        held_mask = ~disc_mask
        forced_mask = (allele == 0) | (allele == 2)
        d_forced = disc_mask & forced_mask
        h_forced = held_mask & forced_mask

        d_joint = int((disc_mask & called_all).sum())
        d_bad = int((disc_mask & conflict).sum())
        h_joint = int((held_mask & called_all).sum())
        h_bad = int((held_mask & conflict).sum())
        d_n_forced = int(d_forced.sum())
        h_n_forced = int(h_forced.sum())

        fail_reasons: list[str] = []
        if d_n_forced < args.min_forced_per_half or h_n_forced < args.min_forced_per_half:
            fail_reasons.append("few_forced_sites")
        if d_bad > args.max_conflict_frac * max(1, d_joint) or h_bad > args.max_conflict_frac * max(1, h_joint):
            fail_reasons.append("carrier_conflicts")
        tpl_ok = len(fail_reasons) == 0

        if not tpl_ok:
            loci_summary_rows.append(dict(
                locus_id=loc.locus_id, source=loc.source, chrom=ch,
                start_bp=loc.start_bp, end_bp=loc.end_bp,
                start_cm=round(loc.start_cm, 4), end_cm=round(loc.end_cm, 4),
                length_cm=round(loc.length_cm, 3),
                members=",".join(loc.members), n_members=len(loc.members),
                n_poly_sites=n_poly, d_joint=d_joint, d_bad=d_bad, d_forced=d_n_forced,
                h_joint=h_joint, h_bad=h_bad, h_forced=h_n_forced, template_ok=0,
                fail_reason=",".join(fail_reasons),
                control_hits=0, candidate_disc=0, candidate_both_pass=0,
                candidate_low_oh=0, candidate_borderline_oh=0, candidate_continuous=0,
            ))
            continue

        d_sub = loc_ix[d_forced]
        h_sub = loc_ix[h_forced]
        d_all = allele[d_forced]
        h_all = allele[h_forced]
        d_f = np.where(d_all == 2, q_al[d_sub], 1.0 - q_al[d_sub])
        h_f = np.where(h_all == 2, q_al[h_sub], 1.0 - q_al[h_sub])
        d_tv = tv_al[d_sub]
        h_tv = tv_al[h_sub]

        b_lo_chr, chr_slab = get_chr_slab(ch, m_idx_al)
        raw_d = apply_target_het_policy(
            unpack_chr_loci(b_lo_chr, chr_slab, m_idx_al[d_sub]),
            args.target_het_policy,
            rng,
        )
        raw_h = apply_target_het_policy(
            unpack_chr_loci(b_lo_chr, chr_slab, m_idx_al[h_sub]),
            args.target_het_policy,
            rng,
        )

        d_stats = eval_template_stats(raw_d, d_all, d_f, d_tv)
        h_stats = eval_template_stats(raw_h, h_all, h_f, h_tv)
        dn, dz, dtv, dztv, _, d_scr, d_rep = _scores_from_stats(
            *d_stats,
            min_n=args.min_n_half, min_tv=args.min_tv_half,
            min_z=args.min_z_half, min_ztv=args.min_ztv_half,
        )
        hn, hz, htv, hztv, _, h_scr, h_rep = _scores_from_stats(
            *h_stats,
            min_n=args.min_n_half, min_tv=args.min_tv_half,
            min_z=args.min_z_half, min_ztv=args.min_ztv_half,
        )

        # Combine disjoint-half sufficient statistics for full-locus specificity ranks (exact, zero extra alloc)
        full_all = np.concatenate([d_all, h_all])
        full_f = np.concatenate([d_f, h_f])
        full_tv = np.concatenate([d_tv, h_tv])
        full_stats = tuple(ds + hs for ds, hs in zip(d_stats, h_stats))
        fn_all, fz_all, ftv_all, fztv_all, _, _, _ = _scores_from_stats(
            *full_stats,
            min_n=args.min_spec_n, min_tv=args.min_spec_tv,
            min_z=0.0, min_ztv=0.0,
        )

        # Exclude defining carriers (and any aliased carrier IDs matching target bundle)
        mem_set = set(loc.members) | {aliases[m] for m in loc.members if m in aliases}
        not_member = np.asarray([g not in mem_set for g in target_bundle.gids], dtype=bool)

        # Whole-collection specificity ranking across non-members meeting coverage floors
        ok_spec = not_member & (fn_all >= args.min_spec_n) & (ftv_all >= args.min_spec_tv)
        spec_ix = np.flatnonzero(ok_spec)
        spec_order = sorted(
            spec_ix.tolist(),
            key=lambda i: (-float(fz_all[i]), -float(fztv_all[i]), target_bundle.gids[i]),
        )
        rank_z_map = {i: rk for rk, i in enumerate(spec_order, 1)}
        spec_order_tv = sorted(
            spec_ix.tolist(),
            key=lambda i: (-float(fztv_all[i]), -float(fz_all[i]), target_bundle.gids[i]),
        )
        rank_ztv_map = {i: rk for rk, i in enumerate(spec_order_tv, 1)}
        spec_nonctrl = [i for i in spec_order if not ctrl_mask[i]]
        rank_nonctrl_map = {i: rk for rk, i in enumerate(spec_nonctrl, 1)}
        n_spec_tested = len(spec_order)

        # Resolve locus reference date if --date-col is enabled
        carrier_min_date: float | None = loc.locus_date
        if carrier_min_date is None and date_col is not None:
            cdates: list[float] = []
            for m in loc.members:
                if m in target_bundle.id_to_pos and target_dates[target_bundle.id_to_pos[m]] is not None:
                    cdates.append(float(target_dates[target_bundle.id_to_pos[m]]))
                else:
                    am = aliases.get(m, m)
                    if am in dip_date_lookup:
                        cdates.append(dip_date_lookup[am])
            if cdates:
                carrier_min_date = min(cdates)

        def direction_for(ti: int) -> tuple[str, str]:
            if date_col is None or carrier_min_date is None or target_dates[ti] is None:
                return "unknown", "NA"
            delta = float(target_dates[ti]) - float(carrier_min_date)
            if delta < 0.0:
                return "backward", str(round(delta, 2))
            if delta > 0.0:
                return "forward", str(round(delta, 2))
            return "contemporaneous", "0.0"

        both_rep = not_member & d_rep & h_rep
        hit_indices = np.flatnonzero(both_rep).tolist()

        # Apply optional temporal direction filter (controls remain visible unless direction explicitly excludes them)
        if args.direction != "all":
            filtered_hits: list[int] = []
            for ti in hit_indices:
                d_lbl, _ = direction_for(ti)
                if args.direction == "backward" and d_lbl == "backward":
                    filtered_hits.append(ti)
                elif args.direction == "nonforward" and d_lbl in ("backward", "contemporaneous"):
                    filtered_hits.append(ti)
            hit_indices = filtered_hits

        # Precompute consensus forced-site arrays in locus order for 2-cM bin continuity
        loc_forced_sub = loc_ix[forced_mask]
        loc_forced_allele = allele[forced_mask]
        loc_forced_cm = cm_al[loc_forced_sub]
        loc_forced_q = q_al[loc_forced_sub]
        loc_forced_e0 = np.where(loc_forced_allele == 2, 1.0 - loc_forced_q, loc_forced_q)
        flank_mask = (
            (cm_al >= loc.start_cm - args.flank_cm)
            & (cm_al <= loc.end_cm + args.flank_cm)
            & np.isfinite(q_al)
            & (q_al >= args.min_af)
            & (q_al <= args.max_af)
        )

        ctrl_hits_n = 0
        cand_both_n = 0
        cand_low_oh = 0
        cand_bor_oh = 0
        cand_cont = 0

        for ti in hit_indices:
            gid = target_bundle.gids[ti]
            trow = target_bundle.rows[ti]
            is_ctrl = bool(ctrl_mask[ti])
            role_lbl = "control" if is_ctrl else "candidate"
            dir_lbl, delta_str = direction_for(ti)

            # Unpack full aligned chromosome for this target once from cached chromosome slab
            targ_raw_chr = apply_target_het_policy(
                unpack_chr_loci(b_lo_chr, chr_slab, m_idx_al, np.array([ti], dtype=np.int32)),
                args.target_het_policy,
                rng,
            )[0]

            # 1. Per-carrier OH audit first (fast vectorized NumPy); gate per-carrier HMM on OH eligibility
            carrier_ohs: list[dict] = [
                oh_audit_pair(
                    cdata.gt_a1[m_row], targ_raw_chr, bp_al, tv_al,
                    loc.start_bp, loc.end_bp,
                    pad_bp=args.oh_pad_bp,
                    min_hom=args.min_oh_hom,
                    min_tv_hom=args.min_oh_tv,
                )
                for m_row in mem_rows.tolist()
            ]
            best_oh = min(carrier_ohs, key=lambda x: (x["oh_ratio_tv"], x["oh_ratio_all"]))
            worst_oh_all = max(x["oh_ratio_all"] for x in carrier_ohs)
            worst_oh_tv = max(x["oh_ratio_tv"] for x in carrier_ohs)

            run_hmm = args.hmm_all_hits or (
                loc.length_cm >= args.min_locus_cm
                and worst_oh_all < args.max_worst_oh
                and worst_oh_tv < args.max_worst_oh
            )
            if run_hmm:
                min_hmm_all_cm = float("inf")
                min_hmm_tv_cm = float("inf")
                min_hmm_all_gain = float("inf")
                min_hmm_tv_gain = float("inf")
                for m_row in mem_rows.tolist():
                    c_gt = cdata.gt_a1[m_row]
                    hom_fl = flank_mask & ((c_gt == 0) | (c_gt == 2)) & ((targ_raw_chr == 0) | (targ_raw_chr == 2))
                    a_bin = (c_gt[hom_fl] == 2).astype(np.float64)
                    y_bin = (targ_raw_chr[hom_fl] == 2).astype(np.float64)
                    q_u = q_al[hom_fl]
                    cm_u = cm_al[hom_fl]
                    tv_u = tv_al[hom_fl]
                    mis_u = np.abs(a_bin - y_bin)
                    e0_u = np.where(a_bin == 1.0, 1.0 - q_u, q_u)

                    g_all, _, sp_all = hmm_span(
                        cm_u, mis_u, e0_u, loc.start_cm, loc.end_cm, ibd1_scale=args.hmm_ibd1_scale
                    )
                    g_tv, _, sp_tv = hmm_span(
                        cm_u[tv_u], mis_u[tv_u], e0_u[tv_u], loc.start_cm, loc.end_cm, ibd1_scale=args.hmm_ibd1_scale
                    )
                    min_hmm_all_cm = min(min_hmm_all_cm, sp_all)
                    min_hmm_tv_cm = min(min_hmm_tv_cm, sp_tv)
                    min_hmm_all_gain = min(min_hmm_all_gain, g_all)
                    min_hmm_tv_gain = min(min_hmm_tv_gain, g_tv)
            else:
                min_hmm_all_cm = 0.0
                min_hmm_tv_cm = 0.0
                min_hmm_all_gain = 0.0
                min_hmm_tv_gain = 0.0

            # 2. Full-locus consensus mismatch rates on homozygous target calls
            c_raw = np.concatenate([raw_d[ti], raw_h[ti]])
            c_vld = (c_raw == 0) | (c_raw == 2)
            c_mis = c_vld & (c_raw != full_all)
            c_n = int(c_vld.sum())
            c_mis_pct = round(100.0 * int(c_mis.sum()) / max(1, c_n), 3)
            c_exp_pct = round(100.0 * float((1.0 - full_f[c_vld]).mean()), 3) if c_n else 0.0
            c_tv_vld = c_vld & full_tv
            c_tv_n = int(c_tv_vld.sum())
            c_tv_mis_pct = round(100.0 * int((c_mis & full_tv).sum()) / max(1, c_tv_n), 3)
            c_tv_exp_pct = round(100.0 * float((1.0 - full_f[c_tv_vld]).mean()), 3) if c_tv_n else 0.0

            # 3. Sub-bin continuity audit along forced locus sites
            t_loc_f = targ_raw_chr[loc_forced_sub]
            vld_bin = (t_loc_f == 0) | (t_loc_f == 2)
            n_bins, bins_low, frac_low, max_bin_r, longest_low_cm = bin_continuity_audit(
                loc_forced_cm[vld_bin],
                (t_loc_f[vld_bin] != loc_forced_allele[vld_bin]).astype(np.float64),
                loc_forced_e0[vld_bin],
                loc.start_cm,
                loc.end_cm,
                bin_cm=args.bin_cm,
                min_bin_sites=args.min_bin_sites,
            )

            # Descriptive continuity classification
            req_all_cm = max(args.min_hmm_all_cm, args.min_hmm_frac * loc.length_cm)
            req_tv_cm = max(args.min_hmm_tv_cm, 0.40 * loc.length_cm)
            req_bins = 3 if loc.length_cm >= 6.0 else 2
            if loc.length_cm < args.min_locus_cm:
                cont_flag = "short_locus"
            elif (
                min_hmm_all_cm >= req_all_cm
                and min_hmm_tv_cm >= req_tv_cm
                and min_hmm_tv_gain > args.min_hmm_tv_gain
                and worst_oh_all < args.max_worst_oh
                and worst_oh_tv < args.max_worst_oh
                and n_bins >= req_bins
                and frac_low >= args.min_bin_low_frac
            ):
                cont_flag = "continuous_all_carrier"
            else:
                cont_flag = "partial_or_single_carrier"

            if is_ctrl:
                ctrl_hits_n += 1
            else:
                cand_both_n += 1
                if best_oh["oh_tier"] == "low_oh":
                    cand_low_oh += 1
                elif best_oh["oh_tier"] == "borderline_oh":
                    cand_bor_oh += 1
                if cont_flag == "continuous_all_carrier":
                    cand_cont += 1

            rk_z = rank_z_map.get(ti)
            rk_ztv = rank_ztv_map.get(ti)
            rk_nc = rank_nonctrl_map.get(ti)
            pct_z = round(rk_z / n_spec_tested, 6) if (rk_z is not None and n_spec_tested > 0) else "NA"

            row_out = dict(
                locus_id=loc.locus_id,
                source=loc.source,
                chrom=ch,
                start_bp=loc.start_bp,
                end_bp=loc.end_bp,
                start_cm=round(loc.start_cm, 4),
                end_cm=round(loc.end_cm, 4),
                length_cm=round(loc.length_cm, 3),
                members=",".join(loc.members),
                target_role=role_lbl,
                target_id=gid,
                target_master_id=trow["master_id"],
                direction=dir_lbl,
                date_delta=delta_str,
                d_n=int(dn[ti]),
                d_z=round(float(dz[ti]), 4),
                d_tv=int(dtv[ti]),
                d_ztv=round(float(dztv[ti]), 4),
                h_n=int(hn[ti]),
                h_z=round(float(hz[ti]), 4),
                h_tv=int(htv[ti]),
                h_ztv=round(float(hztv[ti]), 4),
                tpl_n=c_n,
                tpl_mis_pct=c_mis_pct,
                tpl_exp_pct=c_exp_pct,
                tpl_tv_n=c_tv_n,
                tpl_tv_mis_pct=c_tv_mis_pct,
                tpl_tv_exp_pct=c_tv_exp_pct,
                full_z=round(float(fz_all[ti]), 4),
                full_ztv=round(float(fztv_all[ti]), 4),
                best_oh_ratio_all=best_oh["oh_ratio_all"],
                best_oh_ratio_tv=best_oh["oh_ratio_tv"],
                worst_oh_ratio_all=round(worst_oh_all, 4),
                worst_oh_ratio_tv=round(worst_oh_tv, 4),
                in_hom_n=best_oh["in_hom_n"],
                in_oh_pct=best_oh["in_oh_pct"],
                out_oh_pct=best_oh["out_oh_pct"],
                in_tv_hom_n=best_oh["in_tv_hom_n"],
                in_tv_oh_pct=best_oh["in_tv_oh_pct"],
                out_tv_oh_pct=best_oh["out_tv_oh_pct"],
                oh_tier=best_oh["oh_tier"],
                n_bins=n_bins,
                bins_low=bins_low,
                frac_bins_low=round(frac_low, 4),
                max_bin_ratio=round(max_bin_r, 4),
                longest_low_cm=round(longest_low_cm, 3),
                min_hmm_all_cm=round(min_hmm_all_cm, 3),
                min_hmm_tv_cm=round(min_hmm_tv_cm, 3),
                min_hmm_all_gain=round(min_hmm_all_gain, 3),
                min_hmm_tv_gain=round(min_hmm_tv_gain, 3),
                continuity_flag=cont_flag,
                collection_tested=n_spec_tested,
                collection_rank_z=rk_z if rk_z is not None else "NA",
                collection_rank_ztv=rk_ztv if rk_ztv is not None else "NA",
                collection_rank_nonctrl_z=rk_nc if rk_nc is not None else "NA",
                collection_pct_z=pct_z,
            )
            for mc in meta_cols:
                row_out[f"meta_{mc}"] = trow.get(mc, "")
            hit_rows.append(row_out)

        # Record whole-collection top-K specificity profiles for loci with hits (or all loci if requested)
        if args.top_specificity > 0 and (hit_indices or args.specificity_all_loci):
            hit_set = set(hit_indices)
            for rk, i_p in enumerate(spec_order[: args.top_specificity], 1):
                c_raw_s = np.concatenate([raw_d[i_p], raw_h[i_p]])
                c_vld_s = (c_raw_s == 0) | (c_raw_s == 2)
                c_mis_s = c_vld_s & (c_raw_s != full_all)
                n_s = int(c_vld_s.sum())
                exp_s = float((1.0 - full_f[c_vld_s]).sum()) if n_s else 0.0
                r_all_s = round(int(c_mis_s.sum()) / max(1e-9, exp_s), 4) if n_s else "NA"
                tv_vld_s = c_vld_s & full_tv
                ntv_s = int(tv_vld_s.sum())
                exptv_s = float((1.0 - full_f[tv_vld_s]).sum()) if ntv_s else 0.0
                r_tv_s = round(int((c_mis_s & full_tv).sum()) / max(1e-9, exptv_s), 4) if ntv_s else "NA"
                dir_s, delta_s = direction_for(i_p)
                srow_out = dict(
                    locus_id=loc.locus_id,
                    chrom=ch,
                    start_cm=round(loc.start_cm, 4),
                    end_cm=round(loc.end_cm, 4),
                    rank_z=rk,
                    total_tested=n_spec_tested,
                    target_role="control" if bool(ctrl_mask[i_p]) else "candidate",
                    passed_two_half=int(i_p in hit_set),
                    target_id=target_bundle.gids[i_p],
                    direction=dir_s,
                    date_delta=delta_s,
                    n_all=int(fn_all[i_p]),
                    n_tv=int(ftv_all[i_p]),
                    z_full=round(float(fz_all[i_p]), 4),
                    ztv_full=round(float(fztv_all[i_p]), 4),
                    mis_ratio_all=r_all_s,
                    mis_ratio_tv=r_tv_s,
                )
                for mc in meta_cols:
                    srow_out[f"meta_{mc}"] = target_bundle.rows[i_p].get(mc, "")
                spec_rows.append(srow_out)

        cand_disc_n = int((not_member & (~ctrl_mask) & d_scr).sum())
        loci_summary_rows.append(dict(
            locus_id=loc.locus_id, source=loc.source, chrom=ch,
            start_bp=loc.start_bp, end_bp=loc.end_bp,
            start_cm=round(loc.start_cm, 4), end_cm=round(loc.end_cm, 4),
            length_cm=round(loc.length_cm, 3),
            members=",".join(loc.members), n_members=len(loc.members),
            n_poly_sites=n_poly, d_joint=d_joint, d_bad=d_bad, d_forced=d_n_forced,
            h_joint=h_joint, h_bad=h_bad, h_forced=h_n_forced, template_ok=1,
            fail_reason="",
            control_hits=ctrl_hits_n, candidate_disc=cand_disc_n,
            candidate_both_pass=cand_both_n,
            candidate_low_oh=cand_low_oh, candidate_borderline_oh=cand_bor_oh,
            candidate_continuous=cand_cont,
        ))

    # Deterministic sort for hits.tsv
    cont_ord = {"continuous_all_carrier": 0, "partial_or_single_carrier": 1, "short_locus": 2}
    oh_ord = {"low_oh": 0, "borderline_oh": 1, "high_oh": 2, "underpowered": 3}
    hit_rows.sort(
        key=lambda r: (
            0 if r["target_role"] == "candidate" else 1,
            cont_ord.get(r["continuity_flag"], 9),
            oh_ord.get(r["oh_tier"], 9),
            float(r["worst_oh_ratio_tv"]),
            -float(r["full_z"]),
            r["locus_id"],
            r["target_id"],
        )
    )

    out_dir: Path = args.out
    out_dir.mkdir(parents=True, exist_ok=True)

    loci_fields = [
        "locus_id", "source", "chrom", "start_bp", "end_bp", "start_cm", "end_cm", "length_cm",
        "members", "n_members", "n_poly_sites", "d_joint", "d_bad", "d_forced",
        "h_joint", "h_bad", "h_forced", "template_ok", "fail_reason",
        "control_hits", "candidate_disc", "candidate_both_pass",
        "candidate_low_oh", "candidate_borderline_oh", "candidate_continuous",
    ]
    hit_fields = [
        "locus_id", "source", "chrom", "start_bp", "end_bp", "start_cm", "end_cm", "length_cm",
        "members", "target_role", "target_id", "target_master_id", "direction", "date_delta",
        "d_n", "d_z", "d_tv", "d_ztv", "h_n", "h_z", "h_tv", "h_ztv",
        "tpl_n", "tpl_mis_pct", "tpl_exp_pct", "tpl_tv_n", "tpl_tv_mis_pct", "tpl_tv_exp_pct",
        "full_z", "full_ztv",
        "best_oh_ratio_all", "best_oh_ratio_tv", "worst_oh_ratio_all", "worst_oh_ratio_tv",
        "in_hom_n", "in_oh_pct", "out_oh_pct", "in_tv_hom_n", "in_tv_oh_pct", "out_tv_oh_pct",
        "oh_tier", "n_bins", "bins_low", "frac_bins_low", "max_bin_ratio", "longest_low_cm",
        "min_hmm_all_cm", "min_hmm_tv_cm", "min_hmm_all_gain", "min_hmm_tv_gain",
        "continuity_flag",
        "collection_tested", "collection_rank_z", "collection_rank_ztv",
        "collection_rank_nonctrl_z", "collection_pct_z",
        *[f"meta_{mc}" for mc in meta_cols],
    ]
    spec_fields = [
        "locus_id", "chrom", "start_cm", "end_cm", "rank_z", "total_tested",
        "target_role", "passed_two_half", "target_id", "direction", "date_delta",
        "n_all", "n_tv", "z_full", "ztv_full", "mis_ratio_all", "mis_ratio_tv",
        *[f"meta_{mc}" for mc in meta_cols],
    ]

    write_tsv(out_dir / "loci_summary.tsv", loci_summary_rows, loci_fields)
    write_tsv(out_dir / "hits.tsv", hit_rows, hit_fields)
    write_tsv(out_dir / "specificity.tsv", spec_rows, spec_fields)

    manifest_rows: list[dict] = []
    for name, digest in sorted(target_bundle.digests.items()):
        manifest_rows.append(dict(kind="target_bundle", name=name, value=str(args.bundle / name), sha256=digest))
    for name, digest in sorted(dip_bundle_digests.items()):
        manifest_rows.append(dict(kind="diploid_bundle", name=name, value=str(args.diploid_bundle / name), sha256=digest))
    for name, digest in sorted(h5_digests.items()):
        manifest_rows.append(dict(kind="diploid_h5", name=name, value=str(args.diploid_h5_dir / name), sha256=digest))
    if args.loci is not None:
        manifest_rows.append(dict(kind="input", name="loci_tsv", value=str(args.loci), sha256=file_sha256(args.loci)))
    if args.id_alias is not None:
        manifest_rows.append(dict(kind="input", name="id_alias", value=str(args.id_alias), sha256=file_sha256(args.id_alias)))
    for mid, rate in sorted(het_rates.items()):
        manifest_rows.append(dict(kind="carrier_het_rate", name=mid, value=f"{rate:.5f}", sha256=""))
    for pr in polarity_rows:
        manifest_rows.append(dict(
            kind="polarity_audit",
            name=f"{pr['carrier']}_chr{pr['chrom']}",
            value=f"n={pr['shared_hom']},conc={pr['concordance']}",
            sha256="",
        ))
    params = dict(
        diploid_source=diploid_source,
        n_targets=n_targets,
        n_af_ref=len(af_rows),
        n_controls=int(ctrl_mask.sum()),
        n_loci=len(loci),
        n_loci_ok=sum(r["template_ok"] for r in loci_summary_rows),
        n_hits=len(hit_rows),
        n_candidate_hits=sum(1 for r in hit_rows if r["target_role"] == "candidate"),
        n_candidate_continuous=sum(
            1 for r in hit_rows
            if r["target_role"] == "candidate" and r["continuity_flag"] == "continuous_all_carrier"
        ),
        block_bp=args.block_bp,
        min_af=args.min_af,
        max_af=args.max_af,
        min_n_half=args.min_n_half,
        min_tv_half=args.min_tv_half,
        min_z_half=args.min_z_half,
        min_ztv_half=args.min_ztv_half,
        bin_cm=args.bin_cm,
        flank_cm=args.flank_cm,
        oh_pad_bp=args.oh_pad_bp,
        direction=args.direction,
        target_het_policy=args.target_het_policy,
        elapsed_sec=round(monotonic() - t0, 3),
    )
    for k, v in params.items():
        manifest_rows.append(dict(kind="param", name=k, value=str(v), sha256=""))
    write_tsv(out_dir / "scan_manifest.tsv", manifest_rows, ["kind", "name", "value", "sha256"])

    print(
        f"Scanned {len(loci)} loci ({params['n_loci_ok']} ok) across {n_targets} targets "
        f"({diploid_source}) in {params['elapsed_sec']}s: "
        f"hits={params['n_hits']} (candidates={params['n_candidate_hits']}, "
        f"continuous={params['n_candidate_continuous']})"
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        description="Diploid consensus-template haplotype scanner and continuity/specificity auditor."
    )
    ap.add_argument("--bundle", type=Path, required=True, help="Target Adaptive Kinship packed bundle directory")
    ap.add_argument("--out", type=Path, required=True, help="Output directory for TSV reports")

    dip = ap.add_argument_group("Diploid carrier genotypes (default: use --bundle itself)")
    dip.add_argument("--diploid-bundle", type=Path, help="Diploid bundle packed via pack_panel.py --het-policy keep")
    dip.add_argument("--diploid-h5-dir", type=Path, help="Optional GLIMPSE2/ancIBD per-chromosome HDF5 dir (requires h5py)")
    dip.add_argument("--h5-pattern", default="ch{chrom}.h5", help="HDF5 filename pattern (default: ch{chrom}.h5)")
    dip.add_argument("--min-gp", type=float, default=0.99, help="Minimum max GP threshold for HDF5 diploid calls (default: 0.99)")
    dip.add_argument("--id-alias", type=Path, help="Optional 2-col TSV mapping panel_id to diploid_id")
    dip.add_argument(
        "--allow-no-het-carriers",
        action="store_true",
        help="Disable guard requiring diploid carriers to exhibit >= 2%% heterozygous calls",
    )

    loc_g = ap.add_argument_group("Shared single-copy loci")
    loc_g.add_argument("--loci", type=Path, help="TSV with locus_id, chrom, members, and start_bp/end_bp or start_cm/end_cm")
    loc_g.add_argument(
        "--locus",
        action="append",
        help="Repeatable inline locus spec: ID:CHROM:START-END[bp|cm]:M1,M2[,...]",
    )
    loc_g.add_argument("--dedup-bp", type=int, default=0, help="Optional deduplication bin in bp for identical carrier sets")

    ref_g = ap.add_argument_group("Reference AF, controls, metadata & chronology")
    ref_g.add_argument("--af-col", help="Subset panel.tsv rows for reference AF via COL=VAL")
    ref_g.add_argument("--af-ids", type=Path, help="Subset reference AF profiles from an ID list or TSV")
    ref_g.add_argument("--min-af-calls", type=int, default=10, help="Minimum called profiles per marker for AF (default: 10)")
    ref_g.add_argument("--control-col", help="Tag positive-control targets via panel.tsv COL=VAL")
    ref_g.add_argument("--control-ids", type=Path, help="Tag positive-control targets from an ID list or TSV")
    ref_g.add_argument("--date-col", help="Numeric mean-date column in panel.tsv for temporal direction labeling")
    ref_g.add_argument(
        "--direction",
        choices=("all", "backward", "nonforward"),
        default="all",
        help="Temporal filter when --date-col is supplied (default: all)",
    )
    ref_g.add_argument("--meta-cols", help="Comma-separated panel.tsv columns to carry into hits.tsv / specificity.tsv")
    ref_g.add_argument("--include-non-primary", action="store_true", help="Include non-PRIMARY rows from target panel.tsv")
    ref_g.add_argument("--no-exclude-regions", action="store_true", help="Keep MHC chr6:25-35Mb and chr8:7-13Mb")
    ref_g.add_argument(
        "--target-het-policy",
        choices=("fractional", "missing", "pseudo-haploid", "reject"),
        default="fractional",
        help="How to treat heterozygote code 1 in target bundle (default: fractional, scoring 0.5)",
    )
    ref_g.add_argument("--seed", type=int, default=2026, help="PRNG seed when --target-het-policy pseudo-haploid")

    thr = ap.add_argument_group("Template, scanning, continuity & specificity thresholds")
    thr.add_argument("--block-bp", type=int, default=250_000, help="Alternating discovery/held-out block size in bp (default: 250000)")
    thr.add_argument("--min-af", type=float, default=0.05, help="Minimum reference AF (default: 0.05)")
    thr.add_argument("--max-af", type=float, default=0.95, help="Maximum reference AF (default: 0.95)")
    thr.add_argument("--min-forced-per-half", type=int, default=32, help="Min forced sites per block half (default: 32)")
    thr.add_argument("--max-conflict-frac", type=float, default=0.025, help="Max carrier OH conflict fraction per half (default: 0.025)")
    thr.add_argument("--min-n-half", type=int, default=25, help="Min target calls per half (default: 25)")
    thr.add_argument("--min-tv-half", type=int, default=5, help="Min target TV calls per half (default: 5)")
    thr.add_argument("--min-z-half", type=float, default=2.5, help="Min standardized score per half (default: 2.5)")
    thr.add_argument("--min-ztv-half", type=float, default=0.0, help="Min TV z-score per half (0.0 enforces > 0; default: 0.0)")
    thr.add_argument("--oh-pad-bp", type=int, default=5_000_000, help="Flank padding excluded around locus for OH background (default: 5000000)")
    thr.add_argument("--min-oh-hom", type=int, default=100, help="Min homozygous sites for OH tier (default: 100)")
    thr.add_argument("--min-oh-tv", type=int, default=20, help="Min TV homozygous sites for OH tier (default: 20)")
    thr.add_argument("--max-worst-oh", type=float, default=0.65, help="Max worst-carrier OH ratio (all & TV) for continuous flag (default: 0.65)")
    thr.add_argument("--bin-cm", type=float, default=2.0, help="Sub-bin width in cM for continuity check (default: 2.0)")
    thr.add_argument("--min-bin-sites", type=int, default=25, help="Min homozygous target sites per continuity bin (default: 25)")
    thr.add_argument("--min-bin-low-frac", type=float, default=0.75, help="Min fraction of low-mismatch bins for continuous flag (default: 0.75)")
    thr.add_argument("--flank-cm", type=float, default=15.0, help="Flank width in cM on each side for 2-state IBD1 HMM (default: 15.0)")
    thr.add_argument("--hmm-ibd1-scale", type=float, default=0.75, help="IBD1 mismatch emission multiplier in 2-state HMM (default: 0.75)")
    thr.add_argument("--min-locus-cm", type=float, default=4.0, help="Min locus length in cM for continuous flag (default: 4.0)")
    thr.add_argument("--min-hmm-all-cm", type=float, default=4.0, help="Min all-SNP HMM span floor in cM (default: 4.0)")
    thr.add_argument("--min-hmm-tv-cm", type=float, default=2.5, help="Min TV HMM span floor in cM (default: 2.5)")
    thr.add_argument("--min-hmm-frac", type=float, default=0.70, help="Min fraction of locus length covered by all-SNP HMM (default: 0.70)")
    thr.add_argument("--min-hmm-tv-gain", type=float, default=1.0, help="Min TV HMM log-likelihood gain (default: 1.0)")
    thr.add_argument(
        "--hmm-all-hits",
        action="store_true",
        help="Run per-carrier 2-state HMM even on hits exceeding --max-worst-oh (slower)",
    )
    thr.add_argument("--min-spec-n", type=int, default=50, help="Min full-locus sites for whole-collection specificity ranking (default: 50)")
    thr.add_argument("--min-spec-tv", type=int, default=10, help="Min full-locus TV sites for whole-collection specificity ranking (default: 10)")
    thr.add_argument("--top-specificity", type=int, default=15, help="Top-K non-member profiles to write per locus in specificity.tsv (default: 15)")
    thr.add_argument("--specificity-all-loci", action="store_true", help="Emit top-K specificity rows even for loci with zero two-half hits")
    return ap


def main(argv: list[str] | None = None) -> int:
    ap = build_parser()
    args = ap.parse_args(argv)
    return run_scan(args)


if __name__ == "__main__":
    raise SystemExit(main())

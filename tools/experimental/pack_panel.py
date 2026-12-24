#!/usr/bin/env python3
"""Experimental generic genotype packer for Adaptive Kinship.

Converts standard PLINK 1.9 (.bed/.bim/.fam) or EIGENSTRAT (.geno/.snp/.ind,
supporting text GENO, binary PACKEDANCESTRYMAP GENO, and binary TGENO) panels
into Adaptive Kinship's three-file input bundle:

  - panel.tsv         (genetic_id, master_id, role, plus optional roster columns)
  - markers.snp       (EIGENSTRAT .snp genetic map in Morgans)
  - panel.npz         (uint8 2-bit packed_mat, Unicode genetic_id, snp_sha256)
  - pack_manifest.tsv (SHA-256 provenance and allele/genotype summary counts)

Archive-agnostic by design: requires only Python 3.10+ and NumPy, and performs
no AADR- or Poseidon-specific metadata parsing.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np

# PLINK 1.9 SNP-major 2-bit codes (LSB-first):
#   00 (0) -> hom A1  -> dosage 2 copies of A1
#   01 (1) -> missing -> code 3
#   10 (2) -> het     -> dosage 1 copy of A1
#   11 (3) -> hom A2  -> dosage 0 copies of A1
PLINK_TO_AK = np.array([2, 3, 1, 0], dtype=np.uint8)
FLIP_DOSAGE = np.array([2, 1, 0, 3], dtype=np.uint8)
PACK_SHIFTS = np.array([6, 4, 2, 0], dtype=np.uint8)
PLINK_SHIFTS = np.array([0, 2, 4, 6], dtype=np.uint8)
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
AMBIGUOUS_PAIRS = {frozenset(("A", "T")), frozenset(("C", "G"))}
VALID_BASES = {"A", "C", "G", "T"}
CHROM_MAP = {"X": 23, "Y": 24, "XY": 25, "MT": 26, "M": 26}
CHUNK_SNPS = 4096


def file_sha256(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(4 << 20), b""):
            h.update(block)
    return h.hexdigest()


def parse_chrom(raw: str) -> int | None:
    s = raw.strip().upper()
    if s.startswith("CHR"):
        s = s[3:]
    if s in CHROM_MAP:
        return CHROM_MAP[s]
    if s.isdigit():
        return int(s)
    return None


def read_fam(path: Path, fid_prefix: bool) -> list[dict[str, str]]:
    rows = []
    with path.open(encoding="utf-8") as f:
        for line_no, line in enumerate(f, 1):
            parts = line.split()
            if not parts:
                continue
            if len(parts) < 2:
                raise ValueError(f"Malformed .fam line {line_no}: expected >= 2 columns")
            fid, iid = parts[0], parts[1]
            sex_code = parts[4] if len(parts) >= 5 else "0"
            sex = {"1": "M", "2": "F"}.get(sex_code, "U")
            gid = f"{fid}:{iid}" if fid_prefix else iid
            rows.append(dict(source_idx=line_no - 1, genetic_id=gid, fid=fid, iid=iid, sex=sex))
    if not rows:
        raise ValueError(f"Empty .fam file: {path}")
    return rows


def read_ind(path: Path) -> list[dict[str, str]]:
    rows = []
    with path.open(encoding="utf-8") as f:
        for line_no, line in enumerate(f, 1):
            parts = line.split()
            if not parts:
                continue
            if len(parts) < 3:
                raise ValueError(f"Malformed .ind line {line_no}: expected 3 columns")
            gid, sex, pop = parts[0], parts[1], parts[2]
            rows.append(dict(source_idx=line_no - 1, genetic_id=gid, sex=sex, group=pop))
    if not rows:
        raise ValueError(f"Empty .ind file: {path}")
    return rows


def select_roster(
    source_rows: list[dict[str, str]],
    roster_path: Path | None,
) -> tuple[list[int], list[dict[str, str]], list[str]]:
    """Resolve sample order, unique genetic_id / master_id, and optional roster overlay."""
    by_id: dict[str, dict[str, str]] = {}
    for r in source_rows:
        gid = r["genetic_id"]
        if gid in by_id:
            raise ValueError(f"Duplicate source genetic_id {gid!r} (pass --fid-prefix for PLINK if FID:IID is unique)")
        by_id[gid] = r

    if roster_path is None:
        fields = ["genetic_id", "master_id", "role"]
        out_rows, keep_idx = [], []
        for r in source_rows:
            gid = r["genetic_id"].strip()
            if not gid or gid.lower() in ("..", "n/a", "na"):
                raise ValueError(f"Invalid empty or placeholder genetic_id {gid!r}")
            keep_idx.append(int(r["source_idx"]))
            out_rows.append(dict(genetic_id=gid, master_id=gid, role="PRIMARY"))
        return keep_idx, out_rows, fields

    with roster_path.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not reader.fieldnames or "genetic_id" not in reader.fieldnames:
            raise ValueError("Custom --roster TSV must contain a 'genetic_id' header column")
        extra_cols = [c for c in reader.fieldnames if c not in ("genetic_id", "master_id", "role")]
        fields = ["genetic_id", "master_id", "role", *extra_cols]
        out_rows, keep_idx = [], []
        seen_gid, seen_mid = set(), set()
        for row_no, r in enumerate(reader, 2):
            gid = (r.get("genetic_id") or "").strip()
            if not gid or gid not in by_id:
                raise ValueError(f"Roster row {row_no}: genetic_id {gid!r} not found in source genotypes")
            if gid in seen_gid:
                raise ValueError(f"Roster row {row_no}: duplicate genetic_id {gid!r}")
            seen_gid.add(gid)
            role = (r.get("role") or "PRIMARY").strip() or "PRIMARY"
            if role not in ("PRIMARY", "SELF_CTRL"):
                raise ValueError(f"Roster row {row_no}: unknown role {role!r}")
            mid = (r.get("master_id") or "").strip() or gid
            if mid.lower() in ("..", "n/a", "na"):
                raise ValueError(f"Roster row {row_no}: invalid master_id {mid!r}")
            if role == "PRIMARY":
                if mid in seen_mid:
                    raise ValueError(f"Roster row {row_no}: duplicate PRIMARY master_id {mid!r}")
                seen_mid.add(mid)
            entry = dict(genetic_id=gid, master_id=mid, role=role)
            for col in extra_cols:
                entry[col] = r.get(col, "")
            keep_idx.append(int(by_id[gid]["source_idx"]))
            out_rows.append(entry)
    if not out_rows:
        raise ValueError(f"No rows selected from roster {roster_path}")
    return keep_idx, out_rows, fields


def read_bim(path: Path, cm_units: str) -> tuple[list[tuple[str, int, float, int, str, str]], str]:
    raw_rows = []
    max_gpos = 0.0
    min_gpos = float("inf")
    with path.open(encoding="utf-8") as f:
        for line_no, line in enumerate(f, 1):
            parts = line.split()
            if not parts:
                continue
            if len(parts) != 6:
                raise ValueError(f"Malformed .bim line {line_no}: expected 6 columns")
            c_raw, sid, gpos_s, bp_s, a1, a2 = parts
            c = parse_chrom(c_raw)
            gpos = float(gpos_s)
            bp = int(bp_s)
            if not np.isfinite(gpos):
                raise ValueError(f"Non-finite genetic position on .bim line {line_no}")
            max_gpos = max(max_gpos, gpos)
            min_gpos = min(min_gpos, gpos)
            raw_rows.append((sid, c if c is not None else 0, gpos, bp, a1.upper(), a2.upper()))
    if not raw_rows:
        raise ValueError(f"Empty .bim file: {path}")
    if cm_units == "auto":
        if max_gpos <= 0.0:
            resolved = "missing"
        elif max_gpos > 10.0:
            resolved = "cm"
        else:
            resolved = "morgans"
    else:
        resolved = cm_units
    scale = 0.01 if resolved == "cm" else 1.0
    if resolved != "missing":
        out = [(sid, c, gpos * scale, bp, a1, a2) for sid, c, gpos, bp, a1, a2 in raw_rows]
    else:
        out = raw_rows
    return out, resolved


def read_snp(path: Path) -> list[tuple[str, int, float, int, str, str]]:
    out = []
    with path.open(encoding="utf-8") as f:
        for line_no, line in enumerate(f, 1):
            parts = line.split()
            if not parts:
                continue
            if len(parts) != 6:
                raise ValueError(f"Malformed .snp line {line_no}: expected 6 columns")
            sid, c_raw, morgans_s, bp_s, a1, a2 = parts
            c = parse_chrom(c_raw)
            morgans = float(morgans_s)
            bp = int(float(bp_s))
            if not np.isfinite(morgans):
                raise ValueError(f"Non-finite genetic position on .snp line {line_no}")
            out.append((sid, c if c is not None else 0, morgans, bp, a1.upper(), a2.upper()))
    if not out:
        raise ValueError(f"Empty .snp file: {path}")
    return out


def build_alignment(
    src_markers: list[tuple[str, int, float, int, str, str]],
    target_snp: Path | None,
    allow_strand_flip: bool,
    map_units: str,
) -> tuple[list[str], np.ndarray, np.ndarray, np.ndarray, Counter]:
    """Return output .snp lines, (src_idx, dst_idx, flip_flag) arrays, and alignment counts."""
    counts = Counter()
    if target_snp is None:
        if map_units == "missing":
            raise ValueError(
                "Source .bim genetic positions are all zero; supply --target-snp with a valid "
                "genetic map in Morgans or use a .bim with genetic positions."
            )
        # Keep autosomal 1..22 biallelic ACGT sites, verify/enforce chromosome ordering.
        kept: list[tuple[int, int, int, str]] = []
        for idx, (sid, c, morgans, bp, a1, a2) in enumerate(src_markers):
            if not 1 <= c <= 22:
                counts["non_autosomal"] += 1
                continue
            if a1 not in VALID_BASES or a2 not in VALID_BASES or a1 == a2:
                counts["non_biallelic_acgt"] += 1
                continue
            if morgans < 0.0:
                raise ValueError(f"Negative genetic position on marker {sid}")
            kept.append((c, bp, idx, f"{sid} {c} {morgans:.6f} {bp} {a1} {a2}\n"))
        if not kept:
            raise ValueError("No valid autosomal biallelic A/C/G/T markers found in source map")
        # Sort stably by chromosome (preserving input within-chromosome order if already sorted, or by bp)
        is_sorted = all(kept[i][0] <= kept[i + 1][0] for i in range(len(kept) - 1))
        if not is_sorted:
            kept.sort(key=lambda t: (t[0], t[1], t[2]))
            counts["reordered_by_chrom_bp"] = 1
        out_lines = [t[3] for t in kept]
        src_idx = np.array([t[2] for t in kept], dtype=np.int64)
        dst_idx = np.arange(len(kept), dtype=np.int64)
        flip = np.zeros(len(kept), dtype=np.uint8)
        counts["matched_direct"] = len(kept)
        return out_lines, src_idx, dst_idx, flip, counts

    # Harmonize strictly onto --target-snp by (chrom, bp) with exact allele matching
    target_lines = target_snp.read_text(encoding="utf-8").splitlines(keepends=True)
    target_markers = read_snp(target_snp)
    if len(target_lines) != len(target_markers):
        raise ValueError("Target .snp file contains blank lines; normalize before alignment")
    lookup: dict[tuple[int, int], tuple[int, str, str] | None] = {}
    for dst_i, (_sid, c, _m, bp, ref, alt) in enumerate(target_markers):
        if not 1 <= c <= 22:
            continue
        key = (c, bp)
        lookup[key] = None if key in lookup else (dst_i, ref, alt)

    seen_src: set[tuple[int, int]] = set()
    matched: dict[tuple[int, int], tuple[int, int, int, str]] = {}
    for src_i, (_sid, c, _m, bp, a1, a2) in enumerate(src_markers):
        if not 1 <= c <= 22:
            counts["non_autosomal"] += 1
            continue
        key = (c, bp)
        if key in seen_src:
            counts["duplicate_source_pos"] += 1 + int(key in matched)
            matched.pop(key, None)
            continue
        seen_src.add(key)
        hit = lookup.get(key)
        if hit is None:
            counts["unmatched_or_dup_target_pos"] += 1
            continue
        dst_i, ref, alt = hit
        if a1 not in VALID_BASES or a2 not in VALID_BASES or a1 == a2:
            counts["non_biallelic_acgt"] += 1
            continue
        if allow_strand_flip and (
            frozenset((a1, a2)) in AMBIGUOUS_PAIRS or frozenset((ref, alt)) in AMBIGUOUS_PAIRS
        ):
            counts["ambiguous_strand_dropped"] += 1
            continue
        if (a1, a2) == (ref, alt):
            matched[key] = (src_i, dst_i, 0, "matched_direct")
        elif (a1, a2) == (alt, ref):
            matched[key] = (src_i, dst_i, 1, "matched_polarity_flip")
        elif allow_strand_flip:
            ca1, ca2 = COMPLEMENT[a1], COMPLEMENT[a2]
            if (ca1, ca2) == (ref, alt):
                matched[key] = (src_i, dst_i, 0, "matched_strand_flip")
            elif (ca1, ca2) == (alt, ref):
                matched[key] = (src_i, dst_i, 1, "matched_strand_and_polarity_flip")
            else:
                counts["allele_mismatch"] += 1
        else:
            counts["allele_mismatch"] += 1

    if not matched:
        raise ValueError("Zero autosomal markers harmonized against --target-snp")
    items = sorted(matched.values(), key=lambda x: x[0])
    for _, _, _, tag in items:
        counts[tag] += 1
    src_idx = np.array([x[0] for x in items], dtype=np.int64)
    dst_idx = np.array([x[1] for x in items], dtype=np.int64)
    flip = np.array([x[2] for x in items], dtype=np.uint8)
    counts["target_total_snps"] = len(target_lines)
    counts["target_unmatched_filled_missing"] = len(target_lines) - len(items)
    return target_lines, src_idx, dst_idx, flip, counts


def apply_het_policy(
    calls: np.ndarray,
    het_policy: str,
    rng: np.random.Generator,
    stats: Counter,
) -> np.ndarray:
    """Apply explicit heterozygote (code 1) policy and update call statistics."""
    hets = calls == 1
    n_het = int(hets.sum())
    stats["raw_heterozygotes"] += n_het
    if n_het > 0:
        if het_policy == "reject":
            raise ValueError(
                f"Detected {n_het} heterozygous genotypes (dosage 1). Adaptive Kinship screens "
                "pseudo-haploid 0/2/3 genotypes; re-run with explicit --het-policy missing, "
                "--het-policy pseudo-haploid --seed <int>, or --het-policy keep."
            )
        if het_policy == "missing":
            calls = calls.copy()
            calls[hets] = 3
        elif het_policy == "pseudo-haploid":
            calls = calls.copy()
            calls[hets] = (rng.integers(0, 2, size=n_het, dtype=np.uint8) * 2).astype(np.uint8)
        elif het_policy == "keep":
            pass
    stats["out_hom_ref_0"] += int((calls == 0).sum())
    stats["out_het_1"] += int((calls == 1).sum())
    stats["out_hom_alt_2"] += int((calls == 2).sum())
    stats["out_missing_3"] += int((calls == 3).sum())
    return calls


def write_chunk_into_packed(packed_mat: np.ndarray, dst_positions: np.ndarray, mat_s_by_n: np.ndarray) -> None:
    """Scatter (k_snps, n_sel) uint8 calls into (n_sel, ceil(n_out/4)) MSB-first packed_mat.

    packed_mat must be pre-initialized to 0xFF (all code 3 = missing).
    """
    # Clear target 2-bit slots (they start as 0b11) and insert exact codes.
    byte_idx = dst_positions >> 2
    shift = (3 - (dst_positions & 3)) * 2
    vals = mat_s_by_n.T  # (n_sel, k_snps)
    # Process by residue mod 4 so indices within a byte never collide!
    for rem in range(4):
        sel = (dst_positions & 3) == rem
        if not np.any(sel):
            continue
        sh = np.uint8((3 - rem) * 2)
        clear_mask = np.uint8(~(3 << sh) & 0xFF)
        b = byte_idx[sel]
        packed_mat[:, b] &= clear_mask
        packed_mat[:, b] |= (vals[:, sel] << sh)


def pack_plink(
    bed_path: Path,
    n_src_ind: int,
    n_src_snp: int,
    keep_ind: np.ndarray,
    src_idx: np.ndarray,
    dst_idx: np.ndarray,
    flip: np.ndarray,
    n_out_snp: int,
    het_policy: str,
    rng: np.random.Generator,
) -> tuple[np.ndarray, Counter]:
    row_bytes = (n_src_ind + 3) // 4
    expected_size = 3 + n_src_snp * row_bytes
    actual_size = bed_path.stat().st_size
    if actual_size != expected_size:
        raise ValueError(f"PLINK .bed size mismatch: expected {expected_size} bytes, got {actual_size}")

    with bed_path.open("rb") as f:
        magic = f.read(3)
        if magic == b"\x6c\x1b\x00":
            raise ValueError("Individual-major PLINK .bed is not supported; convert to SNP-major first")
        if magic != b"\x6c\x1b\x01":
            raise ValueError(f"Invalid PLINK .bed magic bytes: {magic!r}")

        n_sel = len(keep_ind)
        out_bytes = (n_out_snp + 3) // 4
        packed_mat = np.full((n_sel, out_bytes), 0xFF, dtype=np.uint8)
        stats = Counter()

        ind_byte = keep_ind >> 2
        ind_shift = ((keep_ind & 3) * 2).astype(np.uint8)
        # Ensure src_idx is ascending for sequential disk reads
        order = np.argsort(src_idx)
        src_s = src_idx[order]
        dst_s = dst_idx[order]
        flip_s = flip[order]

        pos = 0
        total_m = len(src_s)
        cur_row = 0
        while pos < total_m:
            # Read contiguous slab spanning [src_s[pos], src_s[end-1]] up to CHUNK_SNPS markers
            end = min(pos + CHUNK_SNPS, total_m)
            slab_lo = int(src_s[pos])
            slab_hi = int(src_s[end - 1])
            if slab_hi - slab_lo > 4 * CHUNK_SNPS:
                # Sparse map: read individually via seek inside this batch
                raw_rows = np.empty((end - pos, row_bytes), dtype=np.uint8)
                for k in range(pos, end):
                    f.seek(3 + int(src_s[k]) * row_bytes)
                    raw_rows[k - pos] = np.frombuffer(f.read(row_bytes), dtype=np.uint8)
                cur_row = int(src_s[end - 1]) + 1
            else:
                if slab_lo != cur_row:
                    f.seek(3 + slab_lo * row_bytes)
                buf = f.read((slab_hi - slab_lo + 1) * row_bytes)
                slab = np.frombuffer(buf, dtype=np.uint8).reshape(slab_hi - slab_lo + 1, row_bytes)
                raw_rows = slab[src_s[pos:end] - slab_lo]
                cur_row = slab_hi + 1

            # Extract only selected samples
            codes = (raw_rows[:, ind_byte] >> ind_shift[None, :]) & 3
            calls = PLINK_TO_AK[codes]
            fl = flip_s[pos:end].astype(bool)
            if np.any(fl):
                calls[fl] = FLIP_DOSAGE[calls[fl]]
            calls = apply_het_policy(calls, het_policy, rng, stats)
            write_chunk_into_packed(packed_mat, dst_s[pos:end], calls)
            pos = end
    return packed_mat, stats


def detect_geno_format(geno_path: Path) -> str:
    with geno_path.open("rb") as f:
        head = f.read(8)
    if head.startswith(b"TGENO"):
        return "tgeno"
    if head.startswith(b"GENO"):
        return "packedancestrymap"
    return "eigenstrat_text"


def pack_eigenstrat(
    geno_path: Path,
    n_src_ind: int,
    n_src_snp: int,
    keep_ind: np.ndarray,
    src_idx: np.ndarray,
    dst_idx: np.ndarray,
    flip: np.ndarray,
    n_out_snp: int,
    het_policy: str,
    rng: np.random.Generator,
) -> tuple[np.ndarray, Counter, str]:
    fmt = detect_geno_format(geno_path)
    n_sel = len(keep_ind)
    out_bytes = (n_out_snp + 3) // 4
    packed_mat = np.full((n_sel, out_bytes), 0xFF, dtype=np.uint8)
    stats = Counter()

    order = np.argsort(src_idx)
    src_s = src_idx[order]
    dst_s = dst_idx[order]
    flip_s = flip[order]

    if fmt == "tgeno":
        with geno_path.open("rb") as f:
            hdr = f.read(48).split(b"\0")[0].split()
            if hdr[0] != b"TGENO" or int(hdr[1]) != n_src_ind or int(hdr[2]) != n_src_snp:
                raise ValueError(f"TGENO header {hdr!r} disagrees with .ind ({n_src_ind}) / .snp ({n_src_snp})")
            row_bytes = (n_src_snp + 3) // 4
            expected_size = 48 + n_src_ind * row_bytes
            if geno_path.stat().st_size != expected_size:
                raise ValueError(f"TGENO size mismatch: expected {expected_size}, got {geno_path.stat().st_size}")
            lut = ((np.arange(256)[:, None] >> PACK_SHIFTS) & 3).astype(np.uint8)
            fl_mask = flip_s.astype(bool)
            for out_i, src_person in enumerate(keep_ind):
                f.seek(48 + int(src_person) * row_bytes)
                buf = np.frombuffer(f.read(row_bytes), dtype=np.uint8)
                calls = lut[buf].reshape(-1)[src_s]
                if np.any(fl_mask):
                    calls[fl_mask] = FLIP_DOSAGE[calls[fl_mask]]
                calls = apply_het_policy(calls, het_policy, rng, stats)
                # Pack single person into packed_mat[out_i]
                write_chunk_into_packed(packed_mat[out_i:out_i + 1], dst_s, calls[:, None])
        return packed_mat, stats, fmt

    if fmt == "packedancestrymap":
        rlen = max(48, (n_src_ind + 3) // 4)
        expected_size = (n_src_snp + 1) * rlen
        if geno_path.stat().st_size != expected_size:
            raise ValueError(f"PACKEDANCESTRYMAP size mismatch: expected {expected_size}, got {geno_path.stat().st_size}")
        with geno_path.open("rb") as f:
            hdr = f.read(rlen).split(b"\0")[0].split()
            if hdr[0] != b"GENO" or int(hdr[1]) != n_src_ind or int(hdr[2]) != n_src_snp:
                raise ValueError(f"GENO header {hdr!r} disagrees with .ind ({n_src_ind}) / .snp ({n_src_snp})")
            ind_byte = keep_ind >> 2
            ind_shift = ((3 - (keep_ind & 3)) * 2).astype(np.uint8)
            pos = 0
            total_m = len(src_s)
            while pos < total_m:
                end = min(pos + CHUNK_SNPS, total_m)
                raw_rows = np.empty((end - pos, rlen), dtype=np.uint8)
                for k in range(pos, end):
                    f.seek((1 + int(src_s[k])) * rlen)
                    raw_rows[k - pos] = np.frombuffer(f.read(rlen), dtype=np.uint8)
                calls = ((raw_rows[:, ind_byte] >> ind_shift[None, :]) & 3).astype(np.uint8)
                fl = flip_s[pos:end].astype(bool)
                if np.any(fl):
                    calls[fl] = FLIP_DOSAGE[calls[fl]]
                calls = apply_het_policy(calls, het_policy, rng, stats)
                write_chunk_into_packed(packed_mat, dst_s[pos:end], calls)
                pos = end
        return packed_mat, stats, fmt

    # Text EIGENSTRAT .geno (one line per SNP, ASCII '0', '1', '2', '9')
    ascii_lut = np.full(256, 255, dtype=np.uint8)
    ascii_lut[ord("0")] = 0
    ascii_lut[ord("1")] = 1
    ascii_lut[ord("2")] = 2
    ascii_lut[ord("9")] = 3

    src_to_pos = {int(s): i for i, s in enumerate(src_s)}
    buf_calls: list[np.ndarray] = []
    buf_dst: list[int] = []
    buf_flip: list[int] = []

    def flush() -> None:
        if not buf_calls:
            return
        mat = np.vstack(buf_calls)
        fl = np.array(buf_flip, dtype=bool)
        if np.any(fl):
            mat[fl] = FLIP_DOSAGE[mat[fl]]
        mat = apply_het_policy(mat, het_policy, rng, stats)
        write_chunk_into_packed(packed_mat, np.array(buf_dst, dtype=np.int64), mat)
        buf_calls.clear(); buf_dst.clear(); buf_flip.clear()

    line_count = 0
    with geno_path.open("rb") as f:
        for line_idx, raw_line in enumerate(f):
            line = raw_line.strip()
            if not line:
                continue
            line_count += 1
            if len(line) != n_src_ind:
                raise ValueError(f"Text .geno line {line_idx + 1}: expected {n_src_ind} columns, got {len(line)}")
            hit = src_to_pos.get(line_idx)
            if hit is None:
                continue
            arr = ascii_lut[np.frombuffer(line, dtype=np.uint8)[keep_ind]]
            if np.any(arr == 255):
                raise ValueError(f"Invalid genotype character on text .geno line {line_idx + 1} (allowed: 0,1,2,9)")
            buf_calls.append(arr)
            buf_dst.append(int(dst_s[hit]))
            buf_flip.append(int(flip_s[hit]))
            if len(buf_calls) >= CHUNK_SNPS:
                flush()
    flush()
    if line_count != n_src_snp:
        raise ValueError(f"Text .geno line count ({line_count}) disagrees with .snp ({n_src_snp})")
    return packed_mat, stats, fmt


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    src_grp = ap.add_mutually_exclusive_group(required=True)
    src_grp.add_argument("--plink", type=Path, help="PLINK 1.9 prefix (<prefix>.bed/.bim/.fam)")
    src_grp.add_argument("--eigenstrat", type=Path, help="EIGENSTRAT prefix (<prefix>.geno/.snp/.ind)")
    ap.add_argument("--out", type=Path, required=True, help="Fresh output directory for panel.tsv, markers.snp, panel.npz")
    ap.add_argument("--target-snp", type=Path, help="Optional target EIGENSTRAT .snp grid to harmonize onto by (chrom, bp)")
    ap.add_argument("--roster", type=Path, help="Optional TSV roster (genetic_id, optional master_id/role/metadata) to subset/annotate")
    ap.add_argument("--fid-prefix", action="store_true", help="PLINK only: name individuals FID:IID instead of IID")
    ap.add_argument("--bim-cm-units", choices=("auto", "morgans", "cm"), default="auto",
                    help="Units of PLINK .bim column 3 (default: auto-detect Morgans vs cM; reject all-zero without --target-snp)")
    ap.add_argument("--allow-strand-flip", action="store_true",
                    help="With --target-snp: allow non-ambiguous complement flips (always drops A/T and C/G sites)")
    ap.add_argument("--het-policy", choices=("reject", "missing", "pseudo-haploid", "keep"), default="reject",
                    help="How to handle heterozygous dosage=1 calls (default: reject to protect pseudo-haploid screens)")
    ap.add_argument("--seed", type=int, default=2026, help="PRNG seed for --het-policy pseudo-haploid")
    args = ap.parse_args(argv)

    if args.out.exists() and any(args.out.iterdir()):
        raise ValueError(f"Output directory {args.out} already exists and is non-empty; choose a fresh directory")

    rng = np.random.default_rng(args.seed)
    input_files: list[tuple[str, Path]] = []

    if args.plink is not None:
        bed = Path(str(args.plink) + ".bed")
        bim = Path(str(args.plink) + ".bim")
        fam = Path(str(args.plink) + ".fam")
        for p in (bed, bim, fam):
            if not p.is_file():
                raise FileNotFoundError(f"Missing PLINK input: {p}")
        input_files.extend([("plink_bed", bed), ("plink_bim", bim), ("plink_fam", fam)])
        source_rows = read_fam(fam, args.fid_prefix)
        src_markers, map_units = read_bim(bim, args.bim_cm_units)
        source_fmt = f"plink_snp_major (bim_units={map_units})"
    else:
        geno = Path(str(args.eigenstrat) + ".geno")
        snp = Path(str(args.eigenstrat) + ".snp")
        ind = Path(str(args.eigenstrat) + ".ind")
        for p in (geno, snp, ind):
            if not p.is_file():
                raise FileNotFoundError(f"Missing EIGENSTRAT input: {p}")
        input_files.extend([("eigenstrat_geno", geno), ("eigenstrat_snp", snp), ("eigenstrat_ind", ind)])
        source_rows = read_ind(ind)
        src_markers = read_snp(snp)
        map_units = "morgans"
        source_fmt = "eigenstrat"

    if args.target_snp is not None:
        if not args.target_snp.is_file():
            raise FileNotFoundError(f"Missing --target-snp: {args.target_snp}")
        input_files.append(("target_snp", args.target_snp))
    if args.roster is not None:
        if not args.roster.is_file():
            raise FileNotFoundError(f"Missing --roster: {args.roster}")
        input_files.append(("roster", args.roster))

    keep_list, out_rows, roster_fields = select_roster(source_rows, args.roster)
    keep_ind = np.array(keep_list, dtype=np.int64)
    out_lines, src_idx, dst_idx, flip, align_counts = build_alignment(
        src_markers, args.target_snp, args.allow_strand_flip, map_units
    )

    if args.plink is not None:
        packed_mat, stats = pack_plink(
            bed, len(source_rows), len(src_markers), keep_ind,
            src_idx, dst_idx, flip, len(out_lines), args.het_policy, rng,
        )
    else:
        packed_mat, stats, det_fmt = pack_eigenstrat(
            geno, len(source_rows), len(src_markers), keep_ind,
            src_idx, dst_idx, flip, len(out_lines), args.het_policy, rng,
        )
        source_fmt = det_fmt

    args.out.mkdir(parents=True, exist_ok=True)
    roster_out = args.out / "panel.tsv"
    snp_out = args.out / "markers.snp"
    npz_out = args.out / "panel.npz"
    manifest_out = args.out / "pack_manifest.tsv"

    with roster_out.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, roster_fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out_rows)

    snp_bytes = "".join(out_lines).encode("utf-8")
    snp_out.write_bytes(snp_bytes)
    snp_digest = sha256(snp_bytes).hexdigest()

    gids = np.array([r["genetic_id"] for r in out_rows], dtype="U")
    np.savez(npz_out, genetic_id=gids, packed_mat=packed_mat, snp_sha256=snp_digest)

    manifest_rows = [
        dict(kind="input", name=label, path=p.name, size_bytes=p.stat().st_size, sha256=file_sha256(p))
        for label, p in input_files
    ]
    for label, p in (("panel_tsv", roster_out), ("markers_snp", snp_out), ("panel_npz", npz_out)):
        manifest_rows.append(dict(kind="output", name=label, path=p.name, size_bytes=p.stat().st_size, sha256=file_sha256(p)))
    for k, v in sorted(align_counts.items()):
        manifest_rows.append(dict(kind="alignment", name=k, path="", size_bytes=v, sha256=""))
    for k, v in sorted(stats.items()):
        manifest_rows.append(dict(kind="genotypes", name=k, path="", size_bytes=v, sha256=""))
    manifest_rows.append(dict(kind="meta", name="source_format", path=source_fmt, size_bytes=len(out_rows), sha256=""))
    manifest_rows.append(dict(kind="meta", name="het_policy", path=args.het_policy, size_bytes=args.seed, sha256=""))

    with manifest_out.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, ["kind", "name", "path", "size_bytes", "sha256"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(manifest_rows)

    print(
        f"Packed {len(out_rows)} profiles x {len(out_lines)} markers ({source_fmt}) into {args.out}: "
        f"matched={len(src_idx)}, het_raw={stats['raw_heterozygotes']} (policy={args.het_policy}), "
        f"snp_sha256={snp_digest[:12]}..."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

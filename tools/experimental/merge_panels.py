#!/usr/bin/env python3
"""Experimental multi-bundle merger for Adaptive Kinship packed panels.

Combines two or more packed Adaptive Kinship bundles (each containing panel.tsv,
markers.snp, and panel.npz — e.g. from pack_panel.py or existing AADR caches)
that share the exact same marker map (identical markers.snp SHA-256) into a
single ready-to-screen bundle:

  - panel.tsv          (merged roster with unioned metadata columns + source_bundle)
  - markers.snp        (verified byte-identical shared genetic map)
  - panel.npz          (stacked uint8 2-bit packed_mat, Unicode genetic_id, snp_sha256)
  - merge_manifest.tsv (input bundle provenance, skipped duplicates, output hashes)

Requires only Python 3.10+ and NumPy.
"""
from __future__ import annotations

import argparse
import csv
from hashlib import sha256
from pathlib import Path

import numpy as np

MISSING_TOKENS = frozenset({"", "n/a", "na", ".."})


def file_sha256(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(4 << 20), b""):
            h.update(block)
    return h.hexdigest()


def count_snp_lines(path: Path) -> int:
    with path.open("rb") as f:
        return sum(1 for line in f if line.strip())


def load_bundle(bundle_dir: Path) -> tuple[list[dict[str, str]], list[str], np.ndarray, str, Path, dict[str, str]]:
    roster_p = bundle_dir / "panel.tsv"
    snp_p = bundle_dir / "markers.snp"
    npz_p = bundle_dir / "panel.npz"
    for p in (roster_p, snp_p, npz_p):
        if not p.is_file():
            raise FileNotFoundError(f"Bundle {bundle_dir} missing required file: {p.name}")

    snp_hash = file_sha256(snp_p)
    roster_hash = file_sha256(roster_p)
    npz_hash = file_sha256(npz_p)

    with roster_p.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not reader.fieldnames or not {"genetic_id", "master_id"} <= set(reader.fieldnames):
            raise ValueError(f"{roster_p} must contain 'genetic_id' and 'master_id' columns")
        fieldnames = list(reader.fieldnames)
        rows = list(reader)
    if not rows:
        raise ValueError(f"Empty panel.tsv in bundle {bundle_dir}")

    with np.load(npz_p, allow_pickle=False) as z:
        if "snp_sha256" in z:
            declared = str(z["snp_sha256"])
            if declared != snp_hash:
                raise ValueError(
                    f"Bundle {bundle_dir}: panel.npz snp_sha256 ({declared}) != markers.snp ({snp_hash})"
                )
        gids = [str(x) for x in z["genetic_id"]]
        pmat = np.array(z["packed_mat"], copy=True)

    if pmat.ndim != 2 or pmat.dtype != np.uint8:
        raise ValueError(f"Bundle {bundle_dir}: expected 2D uint8 packed_mat, got shape={pmat.shape} dtype={pmat.dtype}")
    if [r["genetic_id"] for r in rows] != gids:
        raise ValueError(f"Bundle {bundle_dir}: panel.tsv genetic_id order disagrees with panel.npz")
    if pmat.shape[0] != len(rows):
        raise ValueError(f"Bundle {bundle_dir}: packed_mat row count ({pmat.shape[0]}) != roster ({len(rows)})")

    digests = dict(panel_tsv=roster_hash, markers_snp=snp_hash, panel_npz=npz_hash)
    return rows, fieldnames, pmat, snp_hash, snp_p, digests


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--bundle",
        type=Path,
        action="append",
        required=True,
        help="Input packed bundle directory (repeat >= 2 times)",
    )
    ap.add_argument("--out", type=Path, required=True, help="Fresh output directory")
    ap.add_argument(
        "--labels",
        help="Optional comma-separated source_bundle labels matching --bundle order (defaults to directory names)",
    )
    ap.add_argument(
        "--on-duplicate-id",
        choices=("error", "keep-first"),
        default="error",
        help="Behavior when the same genetic_id appears in multiple bundles (default: error)",
    )
    ap.add_argument(
        "--no-bundle-col",
        action="store_true",
        help="Do not append a source_bundle provenance column to panel.tsv",
    )
    args = ap.parse_args(argv)

    if len(args.bundle) < 2:
        raise ValueError("Specify at least two --bundle directories to merge")
    if args.out.exists() and any(args.out.iterdir()):
        raise ValueError(f"Output directory {args.out} already exists and is non-empty; choose a fresh directory")

    if args.labels:
        labels = [s.strip() for s in args.labels.split(",")]
        if len(labels) != len(args.bundle) or any(not x for x in labels):
            raise ValueError("--labels must provide one non-empty label per --bundle")
    else:
        labels = [b.resolve().name for b in args.bundle]

    ref_snp_hash: str | None = None
    ref_snp_path: Path | None = None
    ref_n_bytes: int | None = None

    merged_rows: list[dict[str, str]] = []
    merged_mats: list[np.ndarray] = []
    extra_cols: list[str] = []
    seen_extra: set[str] = {"genetic_id", "master_id", "role"}
    seen_gid: dict[str, str] = {}
    seen_primary_mid: dict[str, str] = {}
    manifest_rows: list[dict[str, str]] = []
    skipped_dups = 0

    for label, bdir in zip(labels, args.bundle):
        rows, fields, pmat, snp_hash, snp_p, digests = load_bundle(bdir)
        if ref_snp_hash is None:
            ref_snp_hash = snp_hash
            ref_snp_path = snp_p
            ref_n_bytes = pmat.shape[1]
            n_snps = count_snp_lines(snp_p)
            if ref_n_bytes != (n_snps + 3) // 4:
                raise ValueError(
                    f"Bundle {bdir}: packed_mat width {ref_n_bytes} disagrees with {n_snps} markers"
                )
        else:
            if snp_hash != ref_snp_hash:
                raise ValueError(
                    f"Marker grid mismatch in bundle {bdir}: snp_sha256={snp_hash} != {ref_snp_hash}. "
                    "Re-pack bundles onto the same --target-snp first."
                )
            if pmat.shape[1] != ref_n_bytes:
                raise ValueError(
                    f"Bundle {bdir}: packed_mat width {pmat.shape[1]} != {ref_n_bytes}"
                )

        for col in fields:
            if col not in seen_extra:
                seen_extra.add(col)
                extra_cols.append(col)

        keep_indices: list[int] = []
        for idx, r in enumerate(rows):
            gid = (r.get("genetic_id") or "").strip()
            mid = (r.get("master_id") or "").strip()
            role = (r.get("role") or "PRIMARY").strip() or "PRIMARY"
            if not gid or gid.lower() in MISSING_TOKENS:
                raise ValueError(f"Bundle {bdir}: invalid genetic_id {gid!r}")
            if not mid or mid.lower() in MISSING_TOKENS:
                raise ValueError(f"Bundle {bdir}: invalid master_id {mid!r} for {gid}")
            if role not in ("PRIMARY", "SELF_CTRL"):
                raise ValueError(f"Bundle {bdir}: unknown role {role!r} for {gid}")

            if gid in seen_gid:
                if args.on_duplicate_id == "error":
                    raise ValueError(
                        f"Duplicate genetic_id {gid!r} in bundle {label!r} (already seen in {seen_gid[gid]!r}); "
                        "pass --on-duplicate-id keep-first to skip later repeats"
                    )
                skipped_dups += 1
                manifest_rows.append(dict(
                    kind="skipped_duplicate", name=gid, bundle=label,
                    rows="1", sha256="", note=f"kept_from:{seen_gid[gid]}",
                ))
                continue

            if role == "PRIMARY" and mid in seen_primary_mid:
                raise ValueError(
                    f"Duplicate PRIMARY master_id {mid!r} for distinct genetic_id {gid!r} "
                    f"(already owned by {seen_primary_mid[mid]!r}); resolve identity or mark SELF_CTRL before merging"
                )

            seen_gid[gid] = label
            if role == "PRIMARY":
                seen_primary_mid[mid] = f"{gid} ({label})"
            entry = dict(r)
            entry["genetic_id"] = gid
            entry["master_id"] = mid
            entry["role"] = role
            if not args.no_bundle_col and "source_bundle" not in entry:
                entry["source_bundle"] = label
            merged_rows.append(entry)
            keep_indices.append(idx)

        if keep_indices:
            merged_mats.append(pmat[np.array(keep_indices, dtype=np.int64)])

        manifest_rows.append(dict(
            kind="input_bundle", name=bdir.name, bundle=label,
            rows=f"{len(keep_indices)}/{len(rows)}",
            sha256=digests["panel_npz"],
            note=f"panel_tsv={digests['panel_tsv'][:12]} markers_snp={digests['markers_snp'][:12]}",
        ))

    if not merged_rows or ref_snp_path is None or ref_snp_hash is None:
        raise ValueError("No rows remained to merge")

    add_bundle_col = (not args.no_bundle_col) and ("source_bundle" not in seen_extra)
    out_fields = ["genetic_id", "master_id", "role", *extra_cols]
    if add_bundle_col:
        out_fields.append("source_bundle")

    stacked = np.vstack(merged_mats)
    gids_arr = np.array([r["genetic_id"] for r in merged_rows], dtype="U")

    args.out.mkdir(parents=True, exist_ok=True)
    out_tsv = args.out / "panel.tsv"
    out_snp = args.out / "markers.snp"
    out_npz = args.out / "panel.npz"
    out_mf = args.out / "merge_manifest.tsv"

    with out_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, out_fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in merged_rows:
            w.writerow({k: r.get(k, "") for k in out_fields})

    snp_bytes = ref_snp_path.read_bytes()
    out_snp.write_bytes(snp_bytes)
    np.savez(out_npz, genetic_id=gids_arr, packed_mat=stacked, snp_sha256=ref_snp_hash)

    for name, p in (("panel_tsv", out_tsv), ("markers_snp", out_snp), ("panel_npz", out_npz)):
        manifest_rows.append(dict(
            kind="output", name=name, bundle="merged",
            rows=str(len(merged_rows)) if name != "markers_snp" else str(count_snp_lines(out_snp)),
            sha256=file_sha256(p), note="",
        ))

    with out_mf.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, ["kind", "name", "bundle", "rows", "sha256", "note"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(manifest_rows)

    print(
        f"Merged {len(args.bundle)} bundles into {args.out}: "
        f"{len(merged_rows)} profiles (skipped_dups={skipped_dups}), "
        f"snp_sha256={ref_snp_hash[:12]}..."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""Shared checks on packed two-bit genotypes, before any sample or marker filtering."""
import csv
from dataclasses import dataclass
import hashlib
from pathlib import Path
import warnings

import numpy as np


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(4 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read(path):
    with Path(path).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def read_archive(path, rows, marker_digest, marker_count, *, require_digest=True):
    """Validate the complete source matrix, including rows the caller may drop."""
    ids = [row.get("genetic_id") for row in rows]
    if not ids or any(not (name or "").strip() for name in ids) or len(set(ids)) != len(ids):
        raise ValueError("Packed panel requires unique, nonempty genetic IDs")
    with np.load(path, allow_pickle=False) as z:
        if "snp_sha256" in z:
            declared = z["snp_sha256"]
            if declared.ndim or str(declared) != marker_digest:
                raise ValueError("Marker map digest mismatch: packed archive and marker map do not match")
        elif require_digest:
            raise ValueError("Missing snp_sha256 in packed archive")
        else:
            warnings.warn("Legacy archive lacks snp_sha256. Marker identity cannot be verified.",
                          RuntimeWarning, stacklevel=2)
        if not {"genetic_id", "packed_mat"} <= set(z.files):
            raise ValueError("Packed archive requires genetic_id and packed_mat")
        stored = z["genetic_id"]
        if stored.ndim != 1 or stored.dtype.kind != "U" or stored.tolist() != ids:
            raise ValueError("Expected Unicode genetic IDs in roster order")
        packed = z["packed_mat"]
    expected = len(ids), (marker_count + 3) // 4
    if marker_count < 1 or packed.dtype != np.uint8 or packed.shape != expected:
        raise ValueError(f"Expected uint8 packed_mat with shape {expected} for {marker_count} markers, "
                         f"got {packed.dtype} with shape {packed.shape}")
    packed.setflags(write=False)
    return packed


@dataclass(frozen=True)
class Bundle:
    rows: list[dict[str, str]]
    fields: list[str]
    packed: np.ndarray
    digests: dict[str, str]

    def indices(self, primary_only):
        return [i for i, row in enumerate(self.rows)
                if not primary_only or (row.get("role") or "PRIMARY").strip() == "PRIMARY"]


def read_bundle(root, marker_count=None):
    """Read a directory with a master roster. Map readers can supply the unfiltered count."""
    root = Path(root)
    digests = {name: digest(root / name) for name in ("panel.tsv", "markers.snp", "panel.npz")}
    with (root / "panel.tsv").open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        fields = reader.fieldnames or []
        rows = list(reader)
    if len(set(fields)) != len(fields) or any(None in r or None in r.values() for r in rows):
        raise ValueError("Expected distinct panel.tsv columns and one value per column")
    if not rows or not {"genetic_id", "master_id"} <= set(fields):
        raise ValueError("Expected a nonempty panel.tsv containing genetic_id and master_id")
    if marker_count is None:
        with (root / "markers.snp").open("rb") as f:
            marker_count = sum(1 for line in f if line.strip())
    packed = read_archive(root / "panel.npz", rows, digests["markers.snp"], marker_count)
    return Bundle(rows, fields, packed, digests)

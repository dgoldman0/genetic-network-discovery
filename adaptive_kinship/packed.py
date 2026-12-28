"""Random access to two-bit panels without estimating cohort-wide frequencies."""
from collections import defaultdict
import math
from pathlib import Path

import numpy as np

from .panels import digest, read


def unpack_dosage(packed, rows, cols):
    """Return a row by marker matrix. Codes 0, 1, 2 are dosages and 3 is missing."""
    rows, cols = np.asarray(rows), np.asarray(cols)
    if (packed.ndim != 2 or packed.dtype != np.uint8 or
            any(x.ndim != 1 or x.dtype.kind not in "iu" or np.any(x < 0)
                for x in (rows, cols))):
        raise ValueError("Expected packed bytes and nonnegative integer index vectors")
    raw = packed[np.ix_(rows, cols // 4)]
    shift = (6 - 2 * (cols % 4)).astype(np.uint8)
    return ((raw >> shift[None, :]) & 3).astype(np.uint8)


def _transversions(markers_path):
    by_chrom = defaultdict(list)
    count = 0
    with Path(markers_path).open(encoding="utf-8") as f:
        for count, line in enumerate(f, 1):
            _, c, g, bp, a, b = line.split()
            if not c.isdigit() or not 1 <= int(c) <= 22:
                continue
            chrom, pos = int(c), int(bp)
            if (chrom == 6 and 25_000_000 <= pos <= 35_000_000 or
                    chrom == 8 and 7_000_000 <= pos <= 13_000_000):
                continue
            if "".join(sorted((a, b))) not in ("AC", "AT", "CG", "GT"):
                continue
            cm = float(g) * 100.0
            if not math.isfinite(cm) or pos < 1:
                raise ValueError("Invalid marker coordinate")
            by_chrom[chrom].append((cm, count - 1))
    tv_map = {}
    for c, items in by_chrom.items():
        items.sort()
        tv_map[c] = (np.array([cm for cm, _ in items], dtype=np.float64),
                     np.array([col for _, col in items], dtype=np.int64))
    return count, tv_map


def load_tv_map(markers_path):
    """Return transversion cM coordinates and original columns, with the panel exclusions."""
    return _transversions(markers_path)[1]


def load_packed_panel(panel_dir, pins=None):
    """Read all rows in original order, with no cohort-dependent filtering or imputation.

    Optional pins map each filename to bytes and sha256. The archive must
    bind its packed rows to the roster and its columns to the marker file.
    """
    root = Path(panel_dir)
    marker_digest = digest(root / "markers.snp")
    if pins is not None:
        for name in ("panel.tsv", "markers.snp", "panel.npz"):
            path = root / name
            if (name not in pins or path.stat().st_size != int(pins[name]["bytes"])
                    or (marker_digest if name == "markers.snp" else digest(path)) != pins[name]["sha256"]):
                raise ValueError(f"Missing pin or digest mismatch for {name}")
    roster = read(root / "panel.tsv")
    ids = [r["genetic_id"] for r in roster]
    with np.load(root / "panel.npz", allow_pickle=False) as z:
        if len(set(ids)) != len(ids) or z["genetic_id"].tolist() != ids:
            raise ValueError("Packed panel needs unique genetic IDs in roster order")
        if "snp_sha256" not in z or str(z["snp_sha256"]) != marker_digest:
            raise ValueError("Marker map digest mismatch inside panel.npz")
        packed = z["packed_mat"]
    count, tv_map = _transversions(root / "markers.snp")
    if packed.dtype != np.uint8 or packed.shape != (len(ids), (count + 3) // 4):
        raise ValueError("Expected one packed byte per four markers in each roster row")
    packed.setflags(write=False)
    return packed, roster, tv_map

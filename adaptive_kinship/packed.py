"""Pack and read two-bit genotype rows without estimating cohort-wide frequencies."""
from collections import defaultdict
import math
from pathlib import Path

import numpy as np

from .bundle import digest, read, read_archive


def pack_dosage(calls):
    """Pack a nonempty uint8 sample-by-marker matrix, four calls per byte.

    Preserve row and marker order. Codes 0, 1 and 2 are dosages, 3 is missing.
    Put the first call in the high two bits. Fill spare slots with 3. The caller
    retains the marker count, map and roster separately.
    """
    if (not isinstance(calls, np.ndarray) or np.ma.isMaskedArray(calls)
            or calls.ndim != 2 or not calls.size or calls.dtype != np.uint8
            or calls.max() > 3):
        raise ValueError("Expected a nonempty uint8 matrix of codes 0 to 3")
    n, width = calls.shape
    packed = np.full((n, (width + 3) // 4), 255, dtype=np.uint8)
    for offset, shift in enumerate((6, 4, 2, 0)):
        values = calls[:, offset::4]
        target = packed[:, :values.shape[1]]
        target &= 255 ^ (3 << shift)
        target |= values << shift
    return packed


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
    count, tv_map = _transversions(root / "markers.snp")
    packed = read_archive(root / "panel.npz", roster, marker_digest, count)
    return packed, roster, tv_map

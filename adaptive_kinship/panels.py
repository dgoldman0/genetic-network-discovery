"""Validated public panel input and per-chromosome sufficient statistics."""
import csv
from dataclasses import dataclass
import hashlib
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(4 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read(path):
    with Path(path).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, rows, fields=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fields or rows[0].keys(), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


@dataclass
class Panel:
    rows: list
    g: np.ndarray
    chrom: np.ndarray
    cm: np.ndarray
    tv: np.ndarray
    freq: np.ndarray
    hs: np.ndarray
    floor: int
    sources: list
    bp: np.ndarray | None = None

    @property
    def slices(self):
        edges = np.searchsorted(self.chrom, np.arange(1, 24))
        return [(k+1, int(edges[k]), int(edges[k+1])) for k in range(22)]

    def fingerprint(self):
        keys = [s["sha256"] for s in self.sources] + [str(self.floor), "moments-v1"]
        return hashlib.sha256("".join(keys).encode()).hexdigest()


def primary_rows(rows, ids):
    if [r["genetic_id"] for r in rows] != list(ids) or len(set(ids)) != len(ids):
        raise ValueError("Genetic IDs must be unique and match the packed matrix in order")
    if any(r.get("role", "PRIMARY") not in ("PRIMARY", "SELF_CTRL") for r in rows):
        raise ValueError("Unknown role")
    keep = [i for i, r in enumerate(rows) if r.get("role", "PRIMARY") == "PRIMARY"]
    selected = [rows[i] for i in keep]
    for key in ("genetic_id", "master_id"):
        values = [r[key].strip() for r in selected]
        if len(set(values)) != len(values) or any(not x or x.lower() in ("..", "n/a") for x in values):
            raise ValueError(f"Primary {key} must be unique and nonempty")
    if len(keep) < 12:
        raise ValueError("Insufficient independent references for even a single split (need >=12 primaries)")
    return selected, keep


def load_panel(roster, archive, snp):
    sources = [dict(input_id=p.name, size_bytes=p.stat().st_size, sha256=digest(p))
               for p in map(Path, (roster, archive, snp))]
    with np.load(archive, allow_pickle=False) as z:
        if "snp_sha256" in z and str(z["snp_sha256"]) != sources[2]["sha256"]:
            raise ValueError("Packed archive and marker map do not match")
        ids = z["genetic_id"]
        if ids.ndim != 1 or ids.dtype.kind != "U":
            raise ValueError("Expected a Unicode vector of genetic IDs")
        rows, keep = primary_rows(read(roster), ids)
        packed = z["packed_mat"]
        if packed.ndim != 2 or packed.shape[0] != len(ids) or packed.dtype != np.uint8:
            raise ValueError("Expected a uint8 packed matrix with one row per ID")
    floor = max(8, min(50, math.ceil(len(keep) / 4)))
    marker, chrom, cm, tv, positions = [], [], [], [], []
    total = 0
    with Path(snp).open() as f:
        for total, line in enumerate(f, 1):
            _, c, morgans, bp, a, b = line.split()
            c, bp = int(c), int(float(bp))
            if not 1 <= c <= 22 or (c == 6 and 25000000 <= bp <= 35000000) or (c == 8 and 7000000 <= bp <= 13000000):
                continue
            if a not in ("A", "C", "G", "T") or b not in ("A", "C", "G", "T") or a == b:
                continue
            marker.append(total - 1)
            positions.append(bp)
            chrom.append(c)
            cm.append(100 * float(morgans))
            tv.append(a + b not in ("AG", "GA", "CT", "TC"))
    if (total + 3)//4 != packed.shape[1]:
        raise ValueError("Marker count does not match packed width")
    markers = np.array(marker, dtype=np.int64)
    chrom = np.asarray(chrom, dtype=np.int16)
    cm = np.array(cm)
    if np.any(np.diff(chrom) < 0) or not np.isfinite(cm).all():
        raise ValueError("Map must be chromosome sorted with finite genetic positions")
    # Copy four adjacent diploid codes per lookup. The word is only a
    # transport unit, so viewing it as bytes restores the original order.
    shifts = np.array([6, 4, 2, 0], dtype=np.uint8)
    codes = (np.arange(256, dtype=np.uint8)[:, None] >> shifts) & 3
    words = codes.view(np.uint32).ravel()
    scratch = np.empty(packed.shape[1], np.uint32)
    decoded = scratch.view(np.uint8)
    cuts = np.flatnonzero(np.diff(markers) != 1) + 1
    spans = []
    if len(markers) and len(cuts) < 64:
        bounds = [0, *cuts.tolist(), len(markers)]
        spans = [(slice(lo, hi), slice(markers[lo], markers[hi-1] + 1))
                 for lo, hi in zip(bounds, bounds[1:])]
    g = np.empty((len(keep), len(marker)), dtype=np.uint8)
    n = np.zeros(len(marker), np.int32)
    dose = np.zeros(len(marker), np.int32)
    for j, row in enumerate(keep):
        np.take(words, packed[row], out=scratch, mode="clip")
        x = g[j]
        if spans:
            for dst, src in spans:
                x[dst] = decoded[src]
        else:
            np.take(decoded, markers, out=x, mode="clip")
        n += x != 3
        dose += x
    # Remove the contribution of missing codes once, after summing rows.
    dose -= 3 * (len(keep) - n)
    del packed
    freq = dose / (2 * np.maximum(n, 1))
    hs = 2 * freq * (1 - freq)
    use = (n >= floor) & (hs >= 0.02)
    if set(chrom[use]) != set(range(1, 23)):
        raise ValueError("Insufficient data on one or more autosomes")
    if not use.all():
        g = np.take(g, np.flatnonzero(use), axis=1, mode="clip")
    return Panel(rows, g, chrom[use], cm[use],
                 np.array(tv)[use], freq[use], hs[use], floor, sources,
                 np.array(positions, dtype=np.int32)[use])


def statistics(x, hs, counter=None):
    """Count shared calls and diploid mismatches, retaining CPU weighting."""
    m = (x != 3).astype(np.float32)
    h = hs.astype(np.float32)
    if counter is None or not x.shape[1]:
        y = np.where(x != 3, x, 0).astype(np.float32) * .5
        a = y @ m.T
        overlap, mismatch = m @ m.T, a + a.T - 2*(y @ y.T)
    else:
        if not counter.diploid:
            raise ValueError("Adaptive Kinship requires a diploid counter")
        overlap, mismatch = counter(x, x)
    return overlap, mismatch, (m*h) @ m.T


def moments(panel, cache=None, *, counter=None):
    """Shape is 3 folds x 2 marker sets x (overlap, mismatch, expectation) x people x people."""
    key = panel.fingerprint()
    if cache and cache.exists():
        with np.load(cache, allow_pickle=False) as z:
            if str(z["key"]) != key:
                raise ValueError("Moments belong to different inputs. Use a fresh cache.")
            sums = z["moments"]
            if sums.shape != (3, 2, 3, len(panel.rows), len(panel.rows)) or sums.dtype != np.float32:
                raise ValueError("Invalid cached moments")
            return sums
    n = len(panel.rows)
    sums = np.zeros((3, 2, 3, n, n), dtype=np.float32)
    for c, start, end in panel.slices:
        for t in range(start, end, 16384):
            sl = slice(t, min(t+16384, end))
            for mode, mask in enumerate((slice(None), panel.tv[sl])):
                x = panel.g[:, sl][:, mask]
                s = sums[(c-1) % 3, mode]
                for k, matrix in enumerate(statistics(x, panel.hs[sl][mask], counter)):
                    s[k] += matrix
                del matrix
    if cache:
        cache.parent.mkdir(exist_ok=True, parents=True)
        with cache.open("xb") as target:
            np.savez(target, key=key, moments=sums)
    return sums

"""Compare full siblings with a parent and child, conditional on first degree."""
import ctypes as ct
from dataclasses import dataclass
from pathlib import Path
import subprocess

import numpy as np

from . import segment, stability
from .panels import ROOT


def compile_model(folder):
    lib = Path(folder)/"first_degree.so"
    subprocess.run(["g++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-shared", "-fPIC",
                    str(ROOT/"first_degree.cpp"), "-o", str(lib)], check=True)
    fit = ct.CDLL(str(lib)).compare_copies
    def pointer(dtype):
        return np.ctypeslib.ndpointer(dtype=dtype, flags="C_CONTIGUOUS")
    f = pointer(np.float64)
    fit.argtypes = [ct.c_int, pointer(np.int32), f, f, pointer(np.int8), ct.c_double, f, f]
    fit.restype = ct.c_int
    return fit


def compare(fit, chrom, cm, background, mismatch, *, error=0., scale=1.):
    """Return chromosome log likelihoods and P(IBD0,1,2 | siblings) at each row.

    The first likelihood column holds the constant one-copy model. Use -1
    for missing observations and grid points. Each autosome starts afresh.
    """
    chrom, cm, background, mismatch = map(np.asarray, (chrom, cm, background, mismatch))
    if (chrom.ndim != 1 or any(x.shape != chrom.shape for x in (cm, background, mismatch))
            or len(cm) >= 2**31//3 or chrom.dtype.kind not in "iu"
            or np.any((chrom < 1) | (chrom > 22)) or np.any(chrom[1:] < chrom[:-1])
            or np.any((chrom[1:] == chrom[:-1]) & (cm[1:] < cm[:-1]))
            or not np.isfinite(cm).all() or not np.isfinite(background).all()
            or np.any((background < 0) | (background > 1))
            or not np.isin(mismatch, (-1, 0, 1)).all()
            or not 0 <= error < .5 or not (np.isfinite(scale) and scale > 0)):
        raise ValueError("Invalid first-degree observations, map or error settings")
    ll, post = np.zeros((22, 2)), np.empty((len(cm), 3))
    b = np.clip(np.ascontiguousarray(background, np.float64)*scale, .005, .495)
    if fit(len(cm), np.ascontiguousarray(chrom, np.int32), np.ascontiguousarray(cm, np.float64),
           b, np.ascontiguousarray(mismatch, np.int8), error, ll, post):
        raise ValueError("Invalid first-degree probabilities")
    return ll, post


def grid(panel):
    """Midpoints of complete 1 cM bins of the retained map, shared by all fits."""
    chunks = []
    for c, start, end in panel.slices:
        cm = panel.cm[start:end]
        if np.any(np.diff(cm) < 0) or cm[-1]-cm[0] > 10000:
            raise ValueError(f"Check chromosome {c} map order and units (Morgans)")
        pos = np.arange(np.ceil(cm[0]), np.floor(cm[-1])) + .5
        chunks.append((np.full(len(pos), c, np.int32), pos))
    return tuple(np.concatenate(parts) for parts in zip(*chunks))


def covered(chrom, cm, intervals):
    mask = np.zeros(len(cm), bool)
    for c, lo, hi in intervals:
        mask |= (chrom == c) & (cm >= lo) & (cm < hi)
    return mask


def select(lib, priority, panel, eligible, mode):
    """The same forward and seeded priority thinning as the stability scan."""
    draws = [[] for _ in range(stability.DRAWS+1)]
    gap = segment.LD_THIN_CM_TV if mode == "tv" else segment.LD_THIN_CM_ALL
    for c, start, end in panel.slices:
        use = eligible[start:end]
        if mode == "tv":
            use = use & panel.tv[start:end]
        ix = np.flatnonzero(use) + start
        if not len(ix):
            continue
        pos = np.ascontiguousarray(panel.cm[ix], np.float64)
        ptr = pos.ctypes.data_as(ct.POINTER(ct.c_double))
        base, kept, control = (np.empty(len(ix), np.int32) for _ in range(3))
        n = lib.greedy_thin_cm(len(ix), ptr, gap, stability.pointer(base))
        draws[0].append(ix[base[:n]])
        for d in range(1, len(draws)):
            count = priority(len(ix), ptr, gap, stability.seed(d, mode, c),
                             n, stability.pointer(base), stability.pointer(kept),
                             stability.pointer(control))
            if not 0 < count <= n:
                raise ValueError(f"Invalid marker selection on chromosome {c}")
            draws[d].append(ix[kept[:count]])
    return [np.concatenate(parts) for parts in draws]


@dataclass
class Map:
    """An ordered marker map with independent evaluation points."""
    chrom: np.ndarray
    cm: np.ndarray
    background: np.ndarray
    mismatch: np.ndarray
    cells: np.ndarray

    @classmethod
    def merge(cls, panel, ix, ids, expected, grid):
        i, j = ids
        c = np.concatenate((panel.chrom[ix], grid[0]))
        t = np.concatenate((panel.cm[ix], grid[1]))
        y = np.concatenate(((panel.g[i, ix] != panel.g[j, ix]).astype(np.int8),
                            np.full(len(grid[0]), -1, np.int8)))
        b = np.concatenate((expected(ix), np.zeros(len(grid[0]))))
        order = np.lexsort((t, c))
        return cls(c[order], t[order], b[order], y[order], np.flatnonzero(order >= len(ix)))

    def evaluate(self, fit, **settings):
        ll, post = compare(fit, self.chrom, self.cm, self.background, self.mismatch, **settings)
        return ll, post[self.cells]

"""Regional correction using a supplied panel and its held-out predictions."""
import ctypes
from pathlib import Path
import subprocess

import numpy as np
from scipy.sparse import csr_matrix
from scipy.spatial.distance import cdist

from .adaptive import passes, screen_mask
from .panels import ROOT

WIDTH = 10.
LIMIT = 16
MIN_COMPARISONS = 6
PRIOR = 500.


def compiler(directory):
    lib = Path(directory)/"peers.so"
    subprocess.run(["gcc", "-O3", "-std=c99", "-shared", "-fPIC", str(ROOT/"regional_peers.c"),
                    "-lm", "-o", str(lib)], check=True)
    func = ctypes.CDLL(str(lib)).regional_peers
    intp = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
    floatp = np.ctypeslib.ndpointer(dtype=np.float32, flags="C_CONTIGUOUS")
    func.argtypes = [ctypes.c_int]*3 + [intp]*4 + [floatp, intp, floatp]
    func.restype = ctypes.c_int
    return func


def intervals(panel):
    # A map can have a short terminal window. Do not borrow across chromosomes.
    raw = np.floor(panel.cm/WIDTH).astype(int)
    change = (np.diff(panel.chrom) != 0) | (np.diff(raw) != 0)
    start = np.r_[0, np.flatnonzero(change)+1]
    stops = np.r_[start[1:], len(raw)]
    windows = [(int(panel.chrom[i]), int(raw[i]), int(i), int(j)) for i, j in zip(start, stops)]
    if len({(c, w) for c, w, _, _ in windows}) != len(windows):
        raise ValueError("Noncontiguous genetic map windows")
    return windows, np.repeat(np.arange(len(start), dtype=np.int32), stops-start)


def similarity(result, sums, held):
    data = [r for r in result.members if r["held"] == held]
    paths = sorted({r["path"] for r in data})
    n = sums.shape[-1]
    u = np.zeros((n, len(paths)))
    components = np.full(n, -1, dtype=np.int32)
    for r in data:
        u[r["idx"], paths.index(r["path"])] = r["weight"]
        components[r["idx"]] = r["component"]
    u /= u.sum(axis=1, keepdims=True)
    common = np.clip(1.-.5*cdist(u, u, "cityblock"), 0., 1.)
    # Training and validation calls only, including when assigning coverage weights.
    calls = np.diag(sums[(held+1)%3, 0, 0] + sums[(held+2)%3, 0, 0]).astype(float)
    depth = np.minimum.outer(calls, calls)/np.maximum(np.maximum.outer(calls, calls), 1.)
    match = common**2 * np.sqrt(depth)
    match[common < .5] = 0.
    return components, match


def select(func, i, j, family, match):
    n = len(family)
    if (not 1 <= n < 46340 or match.shape != (n, n) or family.shape != (n,)
            or i.shape != j.shape or i.ndim != 1 or len(i)*LIMIT >= 2**31
            or any(x.dtype.kind not in "iu" for x in (family, i, j))
            or np.any(family < 0) or np.any(family >= n) or np.any(i >= j)
            or np.any(i < 0) or np.any(j >= n) or not np.isfinite(match).all()):
        raise ValueError("Invalid pair or component indices")
    order = np.argsort(-match, axis=1, kind="stable").astype(np.int32)
    donors = np.zeros((len(i), LIMIT), np.int32)
    weights = np.zeros_like(donors, dtype=np.float32)
    rc = func(n, len(i), LIMIT, *(np.ascontiguousarray(x, np.int32) for x in (i, j, family, order)),
              np.ascontiguousarray(match, np.float32), donors, weights)
    if rc:
        raise MemoryError("Peer selection")
    return donors, weights


def peer_matrix(func, i, j, components, match):
    donors, weights = select(func, i, j, components, match)
    used = weights > 0
    n = len(components)
    keys = np.flatnonzero(np.bincount(donors[used], minlength=n*n))
    lookup = np.zeros(n*n, np.int32)
    lookup[keys] = np.arange(len(keys))
    indptr = np.r_[0, np.cumsum(used.sum(axis=1))].astype(np.int32)
    matrix = csr_matrix((weights[used], lookup[donors[used]], indptr), shape=(len(i), len(keys)))
    return keys//n, keys%n, matrix


def window_stats(panel, w, mode, rows=slice(None)):
    _, _, lo, hi = w
    mask = panel.tv[lo:hi] if mode else slice(None)
    g = panel.g[rows, lo:hi][:, mask]
    m = (g != 3).astype(np.float32)
    y = np.where(g != 3, g, 0).astype(np.float32) * .5
    h = panel.hs[lo:hi][mask].astype(np.float32)
    a = y @ m.T
    return m @ m.T, a + a.T - 2*(y @ y.T), (m*h) @ m.T


def correction(peers, count, mismatch, expected):
    """All arrays except the sparse weights are donor pair by window."""
    supported = (count >= 30).astype(np.float32)
    unweighted = csr_matrix((np.ones_like(peers.data), peers.indices, peers.indptr), shape=peers.shape)
    use = unweighted @ supported >= MIN_COMPARISONS
    bound = .25*expected
    residual = np.clip(mismatch-expected, -bound, bound)
    change = (peers @ (supported*residual))/(PRIOR + peers @ (supported*expected))
    change[~use] = 0.
    return change, use


def regional_fit(panel, sums, result, func, *, pairs=None):
    windows, index = intervals(panel)
    if pairs is None:
        i, j = np.where(np.triu(result.reason == 0, 1))
    else:
        i, j = np.asarray(pairs, dtype=np.intp).T
        if (np.any(i < 0) or np.any(j >= len(panel.rows)) or np.any(i >= j)
                or np.any(result.reason[i, j])):
            raise ValueError("Regional comparisons require scorable pairs in roster order")
    if not len(i):
        raise ValueError("No scorable pairs")
    # Rows of the dense arrays are only the previously scorable pairs.
    factor = np.ones((2, len(i), len(windows)), np.float32)
    delta = np.zeros((2, len(i)))
    report = []
    for held in range(3):
        wi = [k for k, w in enumerate(windows) if (w[0]-1)%3 == held]
        family, match = similarity(result, sums, held)
        a, b, peers = peer_matrix(func, i, j, family, match)
        # Select peers in the full panel. For a targeted review only the
        # endpoints and their selected peers need window statistics.
        rows = slice(None)
        di, dj, ti, tj = a, b, i, j
        if pairs is not None:
            rows = np.unique(np.concatenate((a, b, i, j)))
            di, dj, ti, tj = (np.searchsorted(rows, x) for x in (a, b, i, j))
        print("Held", held, "recipient pairs", len(i), "distinct comparison pairs", len(a), flush=True)
        for mode in range(2):
            pred = result.predictions[held, mode]
            for start in range(0, len(wi), 24):
                chunk = wi[start:start+24]
                donors = np.empty((3, len(a), len(chunk)), dtype=np.float32)
                targets = np.empty((3, len(i), len(chunk)), dtype=np.float32)
                for t, k in enumerate(chunk):
                    for f, matrix in enumerate(window_stats(panel, windows[k], mode, rows)):
                        donors[f, :, t] = matrix[di, dj]
                        targets[f, :, t] = matrix[ti, tj]
                donors[2] *= pred[a, b, None]
                change, supported = correction(peers, *donors)
                expected = targets[2]*pred[i, j, None]
                delta[mode] += np.sum(expected*change, axis=1)
                factor[mode][:, chunk] = 1. + change
                # Evaluate both fits on the exact same windows, including fallbacks.
                ok = targets[0] >= 30
                err = (targets[1]-expected)/np.maximum(expected, 1e-10)
                for t, k in enumerate(chunk):
                    c, bin_id, lo, hi = windows[k]
                    good = ok[:, t]
                    residual = err[good, t]
                    d = change[good, t]
                    active = supported[good, t]
                    report.append(dict(held=held, markers=("all", "tv")[mode], chrom=c,
                        start_cm=bin_id*int(WIDTH), sites=int(panel.tv[lo:hi].sum()) if mode else hi-lo,
                        evaluated=len(d), supported=int(active.sum()),
                        abs_change=round(float(np.abs(d).sum(dtype=float)), 8),
                        squared_base=round(float(np.sum(residual**2)), 8),
                        squared_regional=round(float(np.sum((residual-d)**2)), 8)))
    observed = sums[:, :, 1].sum(axis=0, dtype=float)[:, i, j]
    base = (sums[:, :, 2]*result.predictions).sum(axis=0)[:, i, j]
    expected = base+delta
    ratio = observed/expected
    z = (1-ratio)/np.sqrt(.70/np.maximum(expected, 1)+result.variance[:, i, j])
    return dict(i=i, j=j, factor=factor, index=index, ratio=ratio, z=z,
                trigger=passes(z, ratio), original=screen_mask(result)[i, j],
                expected_ratio=expected/base), report

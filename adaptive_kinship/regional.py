"""Regional correction using a supplied panel and its held-out predictions."""
import ctypes
from pathlib import Path
import subprocess

import numpy as np
from scipy.sparse import csr_matrix
from scipy.spatial.distance import cdist

from .adaptive import passes, screen_mask
from .panels import ROOT, statistics

WIDTH = 10.
LIMIT = 16
MIN_COMPARISONS = 6
PRIOR = 500.
PAIR_BATCH = 65536


def compiler(directory):
    lib = Path(directory)/"peers.so"
    subprocess.run(["gcc", "-O3", "-std=c99", "-shared", "-fPIC", str(ROOT/"regional_peers.c"),
                    "-lm", "-o", str(lib)], check=True)
    func = ctypes.CDLL(str(lib)).regional_peers
    intp = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
    floatp = np.ctypeslib.ndpointer(dtype=np.float32, flags="C_CONTIGUOUS")
    func.argtypes = [ctypes.c_int]*3 + [intp]*5 + [floatp, intp, floatp]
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


def similarity(result, sums, held, recipients=slice(None)):
    data = [r for r in result.members if r["held"] == held]
    paths = sorted({r["path"] for r in data})
    n = sums.shape[-1]
    u = np.zeros((n, len(paths)))
    components = np.full(n, -1, dtype=np.int32)
    for r in data:
        u[r["idx"], paths.index(r["path"])] = r["weight"]
        components[r["idx"]] = r["component"]
    u /= u.sum(axis=1, keepdims=True)
    common = np.clip(1.-.5*cdist(u[recipients], u, "cityblock"), 0., 1.)
    # Training and validation calls only, including when assigning coverage weights.
    calls = (np.diag(sums[(held+1)%3, 0, 0]) + np.diag(sums[(held+2)%3, 0, 0])).astype(float)
    depth = np.minimum.outer(calls[recipients], calls)
    depth /= np.maximum(np.maximum.outer(calls[recipients], calls), 1.)
    match = common**2 * np.sqrt(depth)
    match[common < .5] = 0.
    return components, match


def _prepare(i, j, family, match, recipients=slice(None)):
    n = len(family)
    if not 1 <= n < 46340:
        raise ValueError("Invalid panel size")
    rows = np.arange(n)[recipients]
    if (rows.ndim != 1 or len(rows) > n or match.shape != (len(rows), n) or family.shape != (n,)
            or i.shape != j.shape or i.ndim != 1
            or any(x.dtype.kind not in "iu" for x in (family, i, j))
            or np.any(family < 0) or np.any(family >= n) or np.any(i >= j)
            or np.any(i < 0) or np.any(j >= n) or not np.isfinite(match).all()):
        raise ValueError("Invalid pair or component indices")
    lookup = np.full(n, -1, np.int32)
    lookup[rows] = np.arange(len(rows))
    if np.any(lookup < 0) and (np.any(lookup[i] < 0) or np.any(lookup[j] < 0)):
        raise ValueError("Missing recipient rankings")
    order = np.argsort(-match, axis=1, kind="stable").astype(np.int32)
    return lookup, np.ascontiguousarray(order), np.ascontiguousarray(match, np.float32)


def select(func, i, j, family, match):
    return _select(func, i, j, family, *_prepare(i, j, family, match))


def _select(func, i, j, family, lookup, order, match):
    n = len(family)
    if len(i)*LIMIT >= 2**31:
        raise ValueError("Too many recipient pairs in one batch")
    donors = np.zeros((len(i), LIMIT), np.int32)
    weights = np.zeros_like(donors, dtype=np.float32)
    rc = func(n, len(i), LIMIT, *(np.ascontiguousarray(x, np.int32) for x in (i, j, family)),
              lookup, order, match, donors, weights)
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


def window_stats(panel, w, mode, rows=slice(None), *, counter=None):
    _, _, lo, hi = w
    mask = panel.tv[lo:hi] if mode else slice(None)
    return statistics(panel.g[rows, lo:hi][:, mask], panel.hs[lo:hi][mask], counter)


def _residuals(count, mismatch, expected):
    supported = (count >= 30).astype(np.float32)
    bound = .25*expected
    residual = np.clip(mismatch-expected, -bound, bound)
    return supported, supported*residual, supported*expected


def _correct(peers, supported, residual, expected):
    unweighted = csr_matrix((np.ones_like(peers.data), peers.indices, peers.indptr), shape=peers.shape)
    use = unweighted @ supported >= MIN_COMPARISONS
    change = (peers @ residual)/(PRIOR + peers @ expected)
    change[~use] = 0.
    return change, use


def correction(peers, count, mismatch, expected):
    """All arrays except the sparse weights are donor pair by window."""
    return _correct(peers, *_residuals(count, mismatch, expected))


def _peer_batches(func, i, j, family, match, batch_size, targeted, recipients):
    """Sort once per fold. Preserve the native donor order within each row."""
    n = len(family)
    lookup, order, match = _prepare(i, j, family, match, recipients)
    batches = []
    included = np.zeros(n, bool)
    for start in range(0, len(i), batch_size):
        sl = slice(start, start+batch_size)
        donors, weights = _select(func, i[sl], j[sl], family, lookup, order, match)
        used = weights > 0
        codes = donors[used]
        indptr = np.r_[0, np.cumsum(used.sum(axis=1))].astype(np.int32)
        batches.append((sl, weights[used], codes, indptr))
        if targeted:
            included[codes//n] = included[codes%n] = True

    # Named reviews retain the same reduced row set across all batches.
    rows = slice(None)
    size = n
    if targeted:
        included[i] = included[j] = True
        rows = np.flatnonzero(included)
        size = len(rows)
        remap = np.empty(n, np.int32)
        remap[rows] = np.arange(size)
        i, j = remap[i], remap[j]
    # Routed pairs often use only a few of the possible donors. Keep the
    # full matrix product for reproducible BLAS rounding, then gather just
    # the donor entries needed for correction.
    donor_rows = None
    columns = size*size
    if len(i)*LIMIT < columns//4:
        donor_rows = np.unique(np.concatenate([block[2] for block in batches]))
        columns = len(donor_rows)
    for k, (sl, weights, codes, indptr) in enumerate(batches):
        if donor_rows is not None:
            codes = np.searchsorted(donor_rows, codes).astype(np.int32)
        elif targeted:
            codes = remap[codes//n]*size + remap[codes%n]
        batches[k] = sl, csr_matrix((weights, codes, indptr), shape=(len(i[sl]), columns))
    if donor_rows is not None:
        a, b = divmod(donor_rows, n)
        donor_rows = (remap[a], remap[b]) if targeted else (a, b)
    return rows, i, j, batches, donor_rows


def _window_changes(matrices, pred, batches, size, donor_rows):
    # The original donor expectations were rounded to float32 before
    # correction. Recipient expectations retain their float64 precision.
    if donor_rows is None:
        count, mismatch, raw = matrices
        expected = raw.copy()
    else:
        count, mismatch, expected = (mat[donor_rows] for mat in matrices)
        pred = pred[donor_rows]
    expected *= pred
    inputs = _residuals(count.ravel(), mismatch.ravel(), expected.ravel())
    change = np.empty(size, np.float32)
    supported = np.empty(size, bool)
    for sl, peers in batches:
        change[sl], supported[sl] = _correct(peers, *inputs)
    return change, supported


def _fold(panel, sums, result, func, windows, held, i, j, batch_size, counter,
          targeted, factor, delta, report):
    # Only named endpoints need rankings. Every profile remains a possible
    # donor, with ties broken in full roster order.
    recipients = np.union1d(i, j) if targeted else slice(None)
    family, match = similarity(result, sums, held, recipients)
    rows, ti, tj, batches, donor_rows = _peer_batches(
        func, i, j, family, match, batch_size, targeted, recipients)
    del match
    wi = [k for k, w in enumerate(windows) if (w[0]-1)%3 == held]
    for mode in range(2):
        pred = result.predictions[held, mode]
        if targeted:
            pred = pred[np.ix_(rows, rows)]
        # Keep the original 24-window float64 sum order. Only one window's
        # genotype products and corrections are live at a time.
        for start in range(0, len(wi), 24):
            chunk = wi[start:start+24]
            terms = np.empty((len(i), len(chunk)), float) if delta is not None else None
            for t, k in enumerate(chunk):
                matrices = window_stats(panel, windows[k], mode, rows, counter=counter)
                change, supported = _window_changes(matrices, pred, batches, len(i), donor_rows)
                if factor is not None:
                    factor[mode, :, k] = 1. + change
                if delta is not None:
                    expected = matrices[2][ti, tj]*pred[ti, tj]
                    terms[:, t] = expected*change
                    good = matrices[0][ti, tj] >= 30
                    err = (matrices[1][ti, tj]-expected)/np.maximum(expected, 1e-10)
                    residual = err[good]
                    d = change[good]
                    c, bin_id, lo, hi = windows[k]
                    report.append(dict(held=held, markers=("all", "tv")[mode], chrom=c,
                        start_cm=bin_id*int(WIDTH), sites=int(panel.tv[lo:hi].sum()) if mode else hi-lo,
                        evaluated=len(d), supported=int(supported[good].sum()),
                        abs_change=round(float(np.abs(d).sum(dtype=float)), 8),
                        squared_base=round(float(np.sum(residual**2)), 8),
                        squared_regional=round(float(np.sum((residual-d)**2)), 8)))
                del matrices
            if delta is not None:
                delta[mode] += terms.sum(axis=1)
            del terms


def regional_fit(panel, sums, result, func, *, pairs=None, batch_size=PAIR_BATCH,
                 counter=None, retain=None):
    """Score every eligible pair. An optional selector keeps only needed factors.

    Without a selector the Python interface returns the original dense factor
    array. Production stability and background runs select after scoring.
    """
    if not 1 <= batch_size < 2**31 // LIMIT:
        raise ValueError("Invalid regional pair batch size")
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
    factor = None
    if retain is None or pairs is not None or len(i) <= batch_size:
        factor = np.empty((2, len(i), len(windows)), np.float32)
    delta = np.zeros((2, len(i)))
    report = []
    for held in range(3):
        _fold(panel, sums, result, func, windows, held, i, j, batch_size, counter,
              pairs is not None, factor, delta, report)
    observed, base = np.empty((2, 2, len(i)))
    for start in range(0, len(i), batch_size):
        sl = slice(start, start+batch_size)
        a, b = i[sl], j[sl]
        observed[:, sl] = sums[:, :, 1][..., a, b].sum(axis=0, dtype=float)
        base[:, sl] = (sums[:, :, 2][..., a, b]*result.predictions[..., a, b]).sum(axis=0)
    expected = base+delta
    ratio = observed/expected
    z = (1-ratio)/np.sqrt(.70/np.maximum(expected, 1)+result.variance[:, i, j])
    data = dict(i=i, j=j, index=index, ratio=ratio, z=z, trigger=passes(z, ratio),
                original=screen_mask(result)[i, j], expected_ratio=expected/base)
    if retain is not None:
        mask = np.asarray(retain(data))
        if mask.shape != i.shape or mask.dtype != bool:
            raise ValueError("Expected one boolean per regional pair")
        keep = np.flatnonzero(mask)
        data["factor_pairs"] = keep
        if factor is None:
            # Recompute only the routed corrections. Keep the original
            # matrix geometry so the weighted CPU products round identically.
            factor = np.empty((2, len(keep), len(windows)), np.float32)
            if len(keep):
                for held in range(3):
                    _fold(panel, sums, result, func, windows, held, i[keep], j[keep],
                          batch_size, counter, False, factor, None, None)
        else:
            factor = np.ascontiguousarray(factor[:, keep])
    data["factor"] = factor
    return data, report

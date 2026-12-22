"""Likelihoods of one shared copy, genome-wide path and diploid transmission."""
import ctypes as ct
from functools import lru_cache
from itertools import combinations_with_replacement
from pathlib import Path
import subprocess
from types import SimpleNamespace

import numpy as np

ROOT = Path(__file__).resolve().parent
FIELDS = ("total8", "total12", "n12", "longest")
CONDITIONS = ("reads", "no_extra", "lower_error", "tv", "cost8", "cost12", "single")
RUNS, SIZE, SEED = 8192, 128, 2459124592
EMPTY = -1e6


def engine(folder):
    path = Path(folder)/"pedigree.so"
    subprocess.run(["g++", "-Wall", "-Wextra", "-O3", "-std=c++17", "-fPIC", "-shared",
                    str(ROOT/"pedigree.cpp"), "-o", str(path)], check=True)
    lib = ct.CDLL(str(path))
    i, d = ct.c_int, ct.c_double
    iv, dv, fv, bv = (np.ctypeslib.ndpointer(dtype=v, flags="C_CONTIGUOUS")
                      for v in (np.int32, np.float64, np.float32, np.uint8))
    lib.thin.argtypes, lib.thin.restype = [i, dv, iv, d, iv], i
    lib.infer.argtypes, lib.infer.restype = [fv, iv, d, iv, bv], None
    lib.simulate.argtypes = [ct.c_uint64, i, i, i, i, iv, i, fv, i, i, fv, bv, iv, iv]
    lib.simulate.restype = i
    return lib


def models():
    # The last number is a separate full collateral connection on the other side.
    yield "background", 0, 0, 0
    for kind, name in enumerate(("direct", "full", "half"), 1):
        for d in range(2 if kind == 3 else 1, 8):
            yield f"{name}_{d}", kind, d, 0
    for a, b in combinations_with_replacement(range(4, 8), 2):
        yield f"double_{a}_{b}", 2, a, b


def theoretical(model):
    _, kind, a, b = model
    if not kind:
        return 0., 0.
    if kind == 2 and a == 1:
        return .5, .25
    x, y = 2.**(1-a), 2.**(1-b) if b else 0.
    return x+y-2*x*y, x*y


def grid(p):
    first, edges = [], [0]
    for c in range(1, 23):
        cm = p.cm[p.chrom == c]
        if not np.all(np.diff(cm) >= 0):
            raise ValueError("Unsorted genetic map")
        lo, end = int(np.floor(cm.min()*2)), int(np.floor(cm.max()*2))+1
        first.append(lo)
        edges.append(edges[-1]+end-lo)
    offsets = np.asarray(edges[:-1])-np.asarray(first)
    bins = np.floor(2*p.cm).astype(int)+offsets[p.chrom-1]
    return SimpleNamespace(first=first, edges=np.asarray(edges, np.int32), bins=bins, size=edges[-1])


def summaries(data):
    return dict(zip(FIELDS, (data[0]/2, data[1]/2, int(data[2]), data[3]/2), strict=True))


def infer(lib, grid, score, cost=10):
    if len(score) != grid.size or grid.edges.shape != (23,) or not np.isfinite(score).all():
        raise ValueError("Invalid likelihood track")
    path, data = np.zeros(grid.size, np.uint8), np.empty(4, np.int32)
    lib.infer(np.ascontiguousarray(score, np.float32), grid.edges, cost, data, path)
    return path, summaries(data)


def segments(grid, path):
    for c, (a, b) in enumerate(zip(grid.edges[:-1], grid.edges[1:], strict=True), 1):
        cuts = np.flatnonzero(np.diff(np.r_[0, path[a:b], 0])).reshape(-1, 2)
        for lo, hi in cuts:
            yield c, (grid.first[c-1]+lo)/2, (grid.first[c-1]+hi)/2, a+lo, a+hi


@lru_cache(maxsize=2)
def probabilities(limit=46):
    """Integrate the products of founder-allele probabilities using rising factorials."""
    left, right = np.indices((limit, limit))+.5

    def moment(n, k):
        ans = np.ones_like(left)
        for t in range(n):
            ans *= (left+t if t < k else right+t-k)/(left+right+t)
        return ans

    # Index both genotypes by the number of first alleles (0, 1, 2).
    joint = np.empty((2, 3, 3, limit, limit))
    for i in range(3):
        for j in range(3):
            joint[0, i, j] = (1+(i == 1))*(1+(j == 1))*moment(4, i+j)
            joint[1, i, j] = (moment(3, i+j) if max(i, j) < 2 else 0.) + (
                moment(3, i+j-1) if min(i, j) > 0 else 0.)
    # Directly marginalize to one sampled allele per individual.
    weights = np.array([[1., .5, 0.], [0., .5, 1.]])
    single = np.einsum("ai,bj,pijxy->pabxy", weights, weights, joint)
    return joint, np.log(single[1]/single[0])


def likelihood(a, depth):
    b = depth-a
    x = np.array([a*np.log(.01)+b*np.log(.99), depth*np.log(.5),
                  b*np.log(.01)+a*np.log(.99)])
    return np.exp(x-x.max(axis=0))


def diploid(obs, x, y):
    a, b = likelihood(x, obs.dx), likelihood(y, obs.dy)
    m0, m1 = obs.matrix
    def marginal(m):
        return np.einsum("ijm,im,jm->m", m, a, b)
    return np.log(marginal(m1)/marginal(m0)).clip(-3, 3)


def observation(lib, p, g, refs, x, y, *, tv=False, gap=.02):
    # References are the first and second allele counts in independent samples.
    left, right = refs
    single = isinstance(x, np.ndarray)
    valid = (left+right >= 14) & (left >= 2) & (right >= 2)
    if tv:
        valid &= p.tv
    if single:
        valid &= (x < 2) & (y < 2)
    else:
        valid &= (x.depth > 0) & (y.depth > 0)
    pos = np.flatnonzero(valid)
    keep = np.empty(len(pos), np.int32)
    n = lib.thin(len(pos), p.cm[pos], p.chrom[pos], gap, keep)
    pos = pos[keep[:n]]
    if not n:
        raise ValueError("No markers")
    bins = g.bins[pos]
    a, b = left[pos], right[pos]
    obs = SimpleNamespace(idx=pos, bins=bins, counts=np.bincount(bins, minlength=g.size),
                          a=a, b=b, single=single)
    joint, one = probabilities(121 if max(a.max(), b.max()) > 45 else 46)
    if single:
        obs.matrix = one[:, :, a, b]
        obs.loglr = obs.matrix[x[pos], y[pos], np.arange(n)].clip(-3, 3)
    else:
        obs.dx, obs.dy = x.depth[pos], y.depth[pos]
        obs.matrix = joint[:, :, :, a, b]
        obs.loglr = diploid(obs, x.a[pos], y.a[pos])
    obs.score = aggregate(obs, obs.loglr)
    return obs


def aggregate(obs, values):
    scores = np.bincount(obs.bins, weights=values, minlength=len(obs.counts)).astype(np.float32)
    scores[obs.counts == 0] = EMPTY
    return scores


def profiles(obs, state, error, seed, size=SIZE):
    """Simulate unphased observations with the measured map, depths and local frequencies."""
    rng = np.random.default_rng(seed)
    out = np.empty((size, len(obs.counts)), np.float32)
    index = np.arange(len(obs.a))
    for k in range(size):
        freq = rng.beta(obs.a+.5, obs.b+.5)
        u, v, w, z = (rng.random((4, len(freq))) < freq).astype(np.int8)
        if state >= 1:
            w = u
        if state == 2:
            z = v
        if obs.single:
            i = np.where(rng.random(len(freq)) < .5, u, v)
            j = np.where(rng.random(len(freq)) < .5, w, z)
            values = obs.matrix[i, j, index].clip(-3, 3)
        else:
            x = rng.binomial(obs.dx, error+(.5-error)*(u+v))
            y = rng.binomial(obs.dy, error+(.5-error)*(w+z))
            values = diploid(obs, x, y)
        out[k] = aggregate(obs, values)
    return out

def simulate(lib, g, banks, backgrounds, proxy, model, seed, runs=RUNS, single_only=False):
    nsets = 1 if single_only else 4
    if (banks.shape != (nsets, 3, SIZE, g.size) or backgrounds.shape != proxy.shape or
            backgrounds.shape[1] != g.size or not len(proxy) or
            len(g.edges) != 23 or g.edges[-1] != g.size or model not in list(models())):
        raise ValueError("Simulation inputs inconsistent")
    result = np.empty((runs, 1 if single_only else len(CONDITIONS), 4), np.int32)
    truth = np.empty((runs, 2), np.int32)
    if lib.simulate(seed, *model[1:], runs, g.edges, SIZE, banks,
                    len(proxy), single_only, backgrounds, proxy, result, truth):
        raise ValueError("More than two inherited copies")
    return result, truth

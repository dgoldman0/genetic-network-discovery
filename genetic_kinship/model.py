"""Joint gene drops and exact transmission likelihoods for three unphased single calls.

Each site contributes once. Missing calls are summed out before fitting. Distinct
founder chromosomes use the same uncertain frequency, integrated once per locus.
"""
import ctypes as ct
from functools import lru_cache
from itertools import product

import numpy as np

from ._native import INTS, NUMS, forward

SAMPLES = ("A", "B", "C")
# Partitions of the three sampled copies by founder identity.
PARTITIONS = ((0,1,2), (0,0,1), (0,1,1), (0,1,0), (0,0,0))
CHOICES = np.array(list(product((0,1), repeat=3)), np.int32)
ERROR = .005


@lru_cache(None)
def states(family):
    parents = family.parents()
    # A founder sampled in one transmission has exchangeable homologs.
    bits = [(p,child) for child, pp in parents.items() for p in pp
            if parents[p] or sum(p in q for q in parents.values()) > 1]
    if len(bits) > 12:
        raise ValueError("Pedigree exceeds the small-family state limit")
    masks = np.arange(1 << len(bits))
    order = {}
    for i,(child,pp) in enumerate(parents.items()):
        homologs = [np.full(len(masks), 2*i+k) for k in range(2)]
        for k,p in enumerate(pp):
            which = (masks >> bits.index((p,child))) & 1 if (p,child) in bits else 0
            homologs[k] = order[p][masks,which]
        order[child] = np.column_stack(homologs)
    a,b,c = [order[x][:,col] for x,col in zip(SAMPLES, CHOICES.T, strict=True)]
    codes = (a == b).astype(int) + 2*(b == c) + 3*(a == c)
    codes[codes == 6] = 4
    weights = np.stack([(codes == j).mean(axis=1) for j in range(5)], axis=1)
    distinct, index = np.unique(weights, axis=0, return_inverse=True)
    return np.ascontiguousarray(index.ravel(),np.int32), np.ascontiguousarray(distinct)


def transitions(chrom, cm):
    chrom, cm = np.asarray(chrom), np.asarray(cm, float)
    if (len(cm) == 0 or chrom.shape != cm.shape or cm.ndim != 1 or not np.isfinite(cm).all()
            or np.any(chrom[1:] < chrom[:-1]) or np.any((np.diff(cm) < 0) & (np.diff(chrom) == 0))):
        raise ValueError("Expected sorted nonempty chromosome map")
    reset = np.r_[True, chrom[:-1] != chrom[1:]]
    delta = np.diff(cm, prepend=cm[0])
    delta[reset] = 0
    return np.where(reset, .5, -.5*np.expm1(-.02*delta))


def engine(tmp):
    return forward(tmp, "trio", [INTS, NUMS, NUMS, NUMS], ct.c_double)


def fit(fn, odds, q, models):
    odds = np.ascontiguousarray(odds, np.float64)
    q = np.ascontiguousarray(q, np.float64)
    if (not len(q) or q.shape != (len(q),) or odds.shape != (len(q),5)
            or not np.isfinite(odds).all() or np.any(odds <= 0)
            or not np.isfinite(q).all() or np.any((q < 0) | (q > .5))):
        raise ValueError("Invalid emissions or transition vector")
    scores = {}
    for family in models:
        index, weights = states(family)
        score = fn(len(q), len(index), len(weights), index, weights, odds, q)
        if not np.isfinite(score):
            raise ArithmeticError("Nonfinite forward recursion")
        scores[family.name] = round(score, 7)
    return scores


def probabilities(ones, zeros, error=ERROR):
    """Predict all eight observations under each sampled-copy partition."""
    u, v = np.asarray(ones,float)+.5, np.asarray(zeros,float)+.5
    if (u.shape != v.shape or u.ndim != 1 or not (0 <= error < .5)
            or np.any(u < .5) or np.any(v < .5) or not np.isfinite(u+v).all()):
        raise ValueError("Invalid reference counts or observation error")
    truth = np.zeros((len(u),8,5))
    for j, group in enumerate(PARTITIONS):
        n = max(group)+1
        for unique in product((0,1), repeat=n):
            pattern = sum(unique[g] << (2-i) for i,g in enumerate(group))
            k = sum(unique)
            prob = np.ones(len(u))
            for l in range(n):
                prob *= (u+l if l < k else v+l-k)/(u+v+l)
            truth[:,pattern,j] = prob
    distance = np.sum(CHOICES[:,None,:] != CHOICES[None,:,:], axis=2)
    kernel = error**distance * (1-error)**(3-distance)
    return np.einsum("nij,ik->nkj", truth, kernel)


def emissions(matrix, calls):
    """Rows of calls are sites. A value of 2 denotes a missing archive call."""
    calls = np.asarray(calls)
    if (calls.shape != (len(matrix),3) or not np.isin(calls,[0,1,2]).all()
            or matrix.shape[1:] != (8,5) or np.any((calls == 2).sum(axis=1) > 1)):
        raise ValueError("Need at least two calls per retained site")
    code = (np.where(calls == 2,0,calls) @ np.array([4,2,1])).astype(int)
    obs = matrix[np.arange(len(code)),code]
    i,j = np.where(calls == 2)
    obs[i] += matrix[i, code[i]+(4 >> j)]
    return obs / obs[:,:1]


def mask_ends(calls):
    """Only observe AB or BC. Drop sites lacking B or both other calls."""
    keep = (calls[:,1] < 2) & ((calls[:,0] < 2) | (calls[:,2] < 2))
    data = calls[keep].copy()
    triple = np.flatnonzero((data < 2).all(axis=1))
    data[triple[::2],2] = 2
    data[triple[1::2],0] = 2
    return keep, data


def simulate(family, chrom, cm, ones, zeros, available, rng, error=ERROR):
    """Independent gene drop by physical chromosome, outside the forward algorithm."""
    n = len(cm)
    freq = rng.beta(ones+.5,zeros+.5)
    chroms, begin = np.unique(chrom, return_index=True)
    stops = np.r_[begin[1:], n]
    def gamete(parent):
        out = np.empty(n, bool)
        for start,stop in zip(begin,stops,strict=True):
            length = (cm[stop-1]-cm[start])/100
            cross = np.sort(rng.uniform(0, length, rng.poisson(length)))
            source = (rng.integers(2)+np.searchsorted(cross, (cm[start:stop]-cm[start])/100)) % 2
            out[start:stop] = parent[np.arange(start,stop),source]
        return out
    copies = {}
    for x,pp in family.parents().items():
        inherited = [gamete(copies[p]) for p in pp]
        inherited.extend(rng.random(n) < freq for _ in range(2-len(pp)))
        copies[x] = np.column_stack(inherited)
    data = np.stack([copies[p][np.arange(n),rng.integers(2,size=n)] for p in SAMPLES],axis=1)
    data ^= rng.random(data.shape) < error
    return np.where(available, data, 2).astype(np.uint8)

"""Match pair backgrounds using the inferred family components and mixture weights."""
import ctypes as ct
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import connected_components
from scipy.spatial.distance import cdist

from .panels import ROOT

LIMIT = 64


def profiles(result):
    n = result.overlap.shape[-1]
    linked = np.eye(n, dtype=bool)
    common = np.zeros((n, n))
    for held in range(3):
        rows = [r for r in result.members if r["held"] == held]
        paths = {s: i for i, s in enumerate(sorted({r["path"] for r in rows}))}
        u = np.zeros((n, len(paths)))
        family = np.full(n, -1)
        for r in rows:
            i = r["idx"]
            u[i, paths[r["path"]]] = r["weight"]
            family[i] = r["component"]
        if np.any(family < 0) or np.any(u.sum(axis=1) <= 0):
            raise ValueError("Incomplete inference rotation")
        linked |= family[:, None] == family[None, :]
        u /= u.sum(axis=1, keepdims=True)
        common += np.clip(1.-.5*cdist(u, u, "cityblock"), 0., 1.)
    common /= 3
    _, family = connected_components(linked, directed=False)
    calls = np.diag(result.overlap[0])
    coverage = np.minimum.outer(calls, calls)/np.maximum(np.maximum.outer(calls, calls), 1.)
    coverage = np.where(coverage >= .5, np.sqrt(coverage), 0.)
    return family, coverage*np.where(common >= .5, common, 0.), coverage


def compile_peers():
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp)/"peers.so"
        subprocess.run(["g++", "-std=c++17", "-Wall", "-Wextra", "-O3", "-fPIC", "-shared",
                        str(ROOT/"background_peers.cpp"), "-o", str(out)], check=True)
        func = ct.CDLL(str(out)).peers
    integer = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
    double = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    func.argtypes = [ct.c_int]*4 + [integer]*7 + [double, integer]
    func.restype = None
    return func


def match(func, targets, pool, left, right, overlaps, family, similarity):
    """Return scorable-pair indices. Padding is -1, which is never a reference pair."""
    targets, pool, left, right, sites, tv, family = [np.ascontiguousarray(a, np.int32) for a in
                                                    (targets, pool, left, right, *overlaps, family)]
    n = len(family)
    if (similarity.shape != (n, n) or not np.isfinite(similarity).all() or
            any(x.ndim != 1 for x in (targets, pool, left, right, sites, tv, family)) or
            any(len(x) != len(left) for x in (right, sites, tv)) or
            any(np.any((x < 0) | (x >= n)) for x in (family, left, right)) or
            any(np.any((x < 0) | (x >= len(left))) for x in (targets, pool)) or
            np.any(sites <= 0) or np.any(tv <= 0)):
        raise ValueError("Invalid pair or roster arrays")
    donors = np.full((len(targets), LIMIT), -1, np.int32)
    func(n, len(targets), len(pool), LIMIT, targets, pool, left, right, sites, tv, family,
         np.ascontiguousarray(similarity, np.float64), donors)
    if not np.isin(donors[donors >= 0], pool).all():
        raise ValueError("Reference outside sampled pool")
    # Check disjointness independently, allowing two focal people in one family.
    excluded = (family[left[targets]], family[right[targets]])
    labels = np.concatenate([np.where(donors < 0, -1, family[x[donors]]) for x in (left, right)],
                            axis=1)
    labels.sort(axis=1)
    if (any(np.any(labels == x[:, None]) for x in excluded)
            or np.any((labels[:, 1:] != -1) & (labels[:, 1:] == labels[:, :-1]))):
        raise ValueError("Reused focal or reference family")
    return donors


def select(func, targets, sample, blocked, records, result, data):
    family, matched, coverage = profiles(result)
    i, j = data["i"], data["j"]
    shared = result.overlap[:, i, j].astype(np.int32)
    usable = sample & (family[i] != family[j])
    for k, record in records.items():
        if record["original"] == "check_identity":
            usable[k] = False

    def choose(indices, mask, sim):
        return match(func, indices, np.flatnonzero(mask), i, j, shared, family, sim)

    inferred = choose(targets, usable, matched)
    primary = inferred.copy()
    if blocked.any():
        # Removing unselected edges cannot change a greedy selection.
        redo = np.any((inferred >= 0) & blocked[inferred], axis=1)
        primary[redo] = choose(targets[redo], usable & ~blocked, matched)
    depth = choose(targets, usable & ~blocked, coverage)
    if any(blocked[m[m >= 0]].any() for m in (primary, depth)):
        raise ValueError("A withheld relationship was used for calibration")
    return (primary, depth, inferred), family, usable

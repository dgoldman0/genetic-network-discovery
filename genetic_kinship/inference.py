"""Fit a small pedigree to single-allele calls. All model scores are relative to no recent link."""
from dataclasses import dataclass

import numpy as np

from .model import emissions, fit, mask_ends, transitions

TOL = .00001


@dataclass(frozen=True)
class Observations:
    chrom: np.ndarray
    cm: np.ndarray
    ones: np.ndarray
    zeros: np.ndarray
    calls: np.ndarray
    tv: np.ndarray


def compare(engine, obs, matrix, models):
    """Refit the endpoint-only, disjoint-arm and joint contrasts on one supplied map."""
    calls = obs.calls
    direct = (calls[:,0]<2) & (calls[:,2]<2)
    ends = calls[direct].copy()
    ends[:,1] = 2
    split, arms = mask_ends(calls)
    modes = (("direct",direct,ends), ("arms",split,arms), ("joint",slice(None),calls))
    for mode,mask,data in modes:
        ab,bc,ac = (int(((data[:,x]<2) & (data[:,y]<2)).sum())
                    for x,y in ((0,1),(1,2),(0,2)))
        sizes = dict(sites=len(data), ab=ab, bc=bc, ac=ac)
        if not len(data):
            yield mode, sizes, {}
            continue
        q = transitions(obs.chrom[mask],obs.cm[mask])
        odds = emissions(matrix[mask], data)
        yield mode, sizes, fit(engine, odds, q, models)


def winners(scores, margin=TOL):
    if not scores:
        return []
    return sorted(k for k,v in scores.items() if max(scores.values())-v <= margin)

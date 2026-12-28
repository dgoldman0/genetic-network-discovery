"""Copy sharing in 24 one-centimorgan blocks, with the central eight held out."""
from typing import NamedTuple

import numpy as np


class Path(NamedTuple):
    probability: np.ndarray
    left: np.ndarray
    right: np.ndarray


def block_evidence(ratios, block, capped, cap):
    """Add natural log contrasts after any marker cap, then temper and clip the block."""
    if cap is not None:
        ratios[capped] = np.clip(ratios[capped], -cap, cap)
    sums = np.zeros((24, ratios.shape[1]))
    if block.size:
        starts = np.r_[0, np.flatnonzero(block[1:] != block[:-1]) + 1]
        sums[block[starts]] = np.add.reduceat(ratios, starts, axis=0)
    return np.clip(sums * .25, -6., 6.)


def smooth(evidence, prior):
    """Compute marginals and conditional probabilities of the same state next door."""
    transition = .04 * prior + .96 * np.eye(len(prior))
    diagonal = np.diag(transition)
    likelihood = np.exp(evidence)
    forward = np.empty_like(likelihood)
    left = np.zeros_like(likelihood)
    right = np.zeros_like(likelihood)
    for t, row in enumerate(likelihood):
        before = prior if t == 0 else forward[t-1] @ transition
        if t:
            left[t] = diagonal * forward[t-1] / before
        filtered = before * row
        forward[t] = filtered / filtered.sum()
    # Overwrite forward rows only after the preceding pass has consumed them.
    future = np.ones(len(prior))
    for t in range(len(likelihood)-1, 0, -1):
        weighted = likelihood[t] * future
        future = transition @ weighted
        right[t-1] = diagonal * weighted / future
        future /= future.sum()
        forward[t-1] *= future
        forward[t-1] /= forward[t-1].sum()
    return Path(forward, left, right)


def _flank(evidence, stay):
    """For each central block mix over the eight possible run starts and no contact."""
    decay = np.exp(-.02)
    # Row i starts its run at flank block i. Reset orientation there and
    # propagate through the innermost flank block, conditioning on its calls.
    p = np.full_like(evidence[:8], .5)
    for i in range(8):
        prior = .5 + decay * (p[:i+1] - .5)
        odds = np.exp(evidence[i]) * prior
        p[:i+1] = odds / (odds + (1 - prior))

    # Conditional on reaching block 7, the run starts at i if it continues
    # through i and stops before i-1. stay[0] is zero at the chromosome edge.
    to_start = np.ones_like(p)
    to_start[:7] = np.cumprod(stay[7:0:-1], axis=0)[::-1]
    start = to_start * (1 - stay[:8])
    reach = np.cumprod(stay[8:16], axis=0)[:, None, :]
    mass = np.concatenate((reach * start, 1 - reach), axis=1)
    shifts = np.vstack((p - .5, np.zeros(p.shape[1])))
    side = .5 + (decay**np.arange(1, 9))[:, None, None] * shifts
    return mass, side


def orient(path, evidence):
    """Combine the flank odds *within* each run, leaving the donor fit unchanged."""
    lm, left = _flank(evidence, path.left)
    rm, right = _flank(evidence[::-1], path.right[::-1])
    a, b = left[:, :, None, :], right[::-1, None, :, :]
    yes = a * b
    conditional = yes / (yes + (1-a) * (1-b))
    return np.einsum("tis,tjs,tijs->ts", lm, rm[::-1], conditional)

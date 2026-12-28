"""Fit donors without a child, then predict from the child's two flanks."""
from dataclasses import dataclass
from typing import NamedTuple

import numpy as np

from ._path import Path, block_evidence, orient, smooth
from ._sites import PAIR_PRIOR, PRIOR, VIEWS, conditional
from .frequency import Reference, _freeze, _pair_moments


METHODS = ("joint", "single", "pool", "population", "direct", "no_flanks")


def _dosages(data, shape):
    a = np.asarray(data)
    if (a.shape != shape or a.dtype.kind not in "iu" or np.any(a < 0) or np.any(a > 3)):
        raise ValueError(f"Expected integer dosages 0, 1, 2 or missing 3 with shape {shape}")
    return a.astype(np.uint8, copy=True)


def _select(eligible, mask):
    if mask is None:
        return eligible.copy()
    mask = np.asarray(mask)
    if mask.shape != eligible.shape or mask.dtype != bool:
        raise ValueError("Expected a boolean mask aligned to the reference")
    return eligible & mask


def _checked(p):
    if not np.isfinite(p).all() or np.any(p < -1e-12) or np.any(p > 1 + 1e-12):
        raise ArithmeticError("Invalid allele probability")
    return np.clip(p, 0., 1.)


class Coverage(NamedTuple):
    left: int
    center: int
    right: int


@dataclass(frozen=True, eq=False)
class Prediction:
    """Rows follow METHODS, columns follow indices into the original marker arrays."""
    coverage: Coverage
    best: int
    indices: np.ndarray
    transmitted: np.ndarray
    observed: np.ndarray

    @property
    def supported(self):
        return self.indices.size > 0


@dataclass(frozen=True, eq=False)
class Fit:
    """Frozen donor reconstruction. Only predict() receives child data."""
    reference: Reference
    block: np.ndarray
    fit_mask: np.ndarray
    _donors: np.ndarray
    _path: Path
    _means: np.ndarray

    @property
    def probability(self):
        """Posterior state probabilities by block, in STATES order."""
        return self._path.probability[:, VIEWS[0]]

    @property
    def alleles(self):
        """Two parental allele probabilities per marker and joint state."""
        return self._means[:, VIEWS[0], :2]

    @property
    def other_parent(self):
        """Local first-allele probability conditional on donors and joint state."""
        return self._means[:, VIEWS[0], 2]

    def predict(self, flank, *, available=None, target_mask=None, flank_mask=None, minimum=20):
        """Predict covered parental gaps with all central child alleles hidden.

        available indicates which central child positions can be evaluated.
        The single contributor is chosen before consulting availability.
        flank_mask defaults to the donor fit mask. target_mask defaults to
        all eligible markers. All masks use original marker coordinates.
        """
        if type(minimum) is not int or minimum < 1:
            raise ValueError("Expected a positive coverage minimum")
        flank = _dosages(flank, self.block.shape)
        middle = (self.block >= 8) & (self.block < 16)
        if np.any(flank[middle] != 3):
            raise ValueError("A child call is visible inside the hidden interval")
        eligible = self.reference.eligible
        parent, a, b = self._donors != 3
        gap = middle & ~parent & _select(eligible, target_mask)
        best = int(np.count_nonzero(gap & b) > np.count_nonzero(gap & a))
        targets = np.flatnonzero(_select(gap & (a | b), available))
        use = self.fit_mask if flank_mask is None else _select(eligible, flank_mask)
        seen = use & (flank != 3) & (parent | a | b)
        coverage = Coverage(int((seen & (self.block < 8)).sum()), len(targets),
                            int((seen & (self.block >= 16)).sum()))
        if min(coverage) < minimum:
            empty = np.empty((len(METHODS), 0))
            return Prediction(coverage, best, targets[:0], empty, empty.copy())
        orientation = self._orientation(flank, seen)
        tx, other = self._predictions(orientation, targets, best)
        error = self.reference.error[targets]
        observed = error + (1 - 2*error) * .5 * (tx + other)
        return Prediction(coverage, best, targets, _checked(tx), _checked(observed))

    def _orientation(self, flank, seen):
        ref = self.reference
        # For each possible transmitted copy either parent can have supplied
        # the child's observed draw. The other parent's mean is state-specific.
        # A heterozygote adds coverage but has equal likelihood on either copy.
        seen = seen & (flank != 1)
        means = self._means[seen]
        error = ref.error[seen, None, None]
        truth = .5 * (means[:, :, :2] + means[:, :, 2:])
        likelihood = error + (1 - 2*error) * np.where(flank[seen, None, None] == 2, truth, 1-truth)
        ratios = np.log(likelihood[:, :, 0]) - np.log(likelihood[:, :, 1])
        cap = ref.model.log_cap if ref.model else None
        evidence = block_evidence(ratios, self.block[seen], ~ref.common[seen], cap)
        return orient(self._path, evidence)

    def _predictions(self, orientation, ix, best):
        t = self.block[ix]
        prob = self._path.probability[t]
        a, b, other = self._means[ix].transpose(2, 0, 1)
        p = orientation[t - 8]
        transmitted = prob * (p*a + (1-p)*b)
        background = prob * other
        joint, first, second = VIEWS
        calls = self._donors[1:, ix]
        seen = (calls != 3).astype(float)
        mix = seen / seen.sum(axis=0)

        def combine(values):
            single = np.stack([values[:, s].sum(axis=1) for s in (first, second)])
            return values[:, joint].sum(axis=1), single[best], (mix * single).sum(axis=0)

        # With one shared copy, the transmission and a random contributor
        # draw choose the same founder with probability 1/4. The uncertainty
        # in local frequency also correlates two different founder draws.
        ref = self.reference
        mu, var, e = ref.mean[ix], ref.variance[ix], ref.error[ix]
        signal = 1 - 2*e
        x = (mix * calls).sum(axis=0) * .5
        # Evaluate both outcomes directly. Even when one frequency rounds
        # to one, the opposite observation can have positive probability.
        zero, mixed, two = _pair_moments(ref.moments[ix])
        f = e + signal * (two + mixed)
        opposite = e + signal * (zero + mixed)
        scale = signal * (x/f - (1-x)/opposite)
        direct_other = mu + var * scale
        direct = direct_other + .25 * mixed * scale
        unoriented = ((a[:, joint] + b[:, joint]) * .5 * prob[:, joint]).sum(axis=1)
        other_views = combine(background)
        return (np.stack((*combine(transmitted), mu, direct, unoriented)),
                np.stack((*other_views, mu, direct_other, other_views[0])))


def reconstruct(reference, donors, block, *, fit_mask=None):
    """Fit one parent and two contributors, using selected markers for state inference."""
    if not isinstance(reference, Reference):
        raise ValueError("Expected a prepared reference")
    m = len(reference.eligible)
    donors = _dosages(donors, (3, m))
    block = np.asarray(block)
    if (block.shape != (m,) or block.dtype.kind not in "iu" or np.any(block > 23)
            or np.any(block < 0) or np.any(block[1:] < block[:-1])):
        raise ValueError("Expected sorted block indices from 0 through 23")
    block = block.astype(np.intp, copy=True)
    use = _select(reference.eligible, fit_mask)
    likelihood, means = conditional(reference, donors)
    logp = np.log(likelihood[use])
    for view in VIEWS:
        logp[:, view] -= logp[:, view.start, None]
    cap = reference.model.log_cap if reference.model else None
    evidence = block_evidence(logp, block[use], ~reference.common[use], cap)
    paths = [smooth(evidence[:, view], prior)
             for view, prior in zip(VIEWS, (PRIOR, PAIR_PRIOR, PAIR_PRIOR), strict=True)]
    path = Path(*(np.concatenate(arrays, axis=1) for arrays in zip(*paths)))
    _freeze(block, donors, use, means, *path)
    return Fit(reference, block, use, donors, path, means)

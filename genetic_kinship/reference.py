"""Per-marker counts for one randomly sampled allele per reference profile."""
from typing import NamedTuple

import numpy as np


class ReferenceCounts(NamedTuple):
    """Numbers of profiles with first-allele dosages 0, 1 and 2."""

    zero: np.ndarray
    one: np.ndarray
    two: np.ndarray

    @property
    def observed(self):
        return self.zero + self.one + self.two

    @property
    def first(self):
        """Expected first-allele count, allowing a half draw from a heterozygote."""
        return self.two + .5 * self.one

    @property
    def smoothed(self):
        """First-allele frequency with half a draw added to each allele."""
        return (self.first + .5) / (self.observed + 1)

    @property
    def minor(self):
        return np.minimum(self.zero, self.two) + .5 * self.one

    @property
    def minor_profiles(self):
        """Distinct profiles carrying the less frequent allele, including heterozygotes."""
        return np.minimum(self.zero, self.two) + self.one

    def pair_counts(self):
        """Unordered pairs of distinct profiles and expected disagreeing draws."""
        n = self.observed
        pairs = n * (n - 1) // 2
        # Opposite homozygotes always disagree. Any pair involving at
        # least one heterozygote disagrees half the time.
        mixed = self.one * (self.zero + self.two) + self.one * (self.one - 1) // 2
        return pairs, self.zero * self.two + .5 * mixed

    def uniform_holdouts(self, minimum):
        """Count held-out profiles and disagreements when all remaining calls agree."""
        if type(minimum) is not int or minimum < 1:
            raise ValueError("Expected a positive minimum reference size")
        n = self.observed
        # Either allele can be uniform after omitting a profile. With just
        # two opposite homozygotes, each is a valid holdout for the other.
        trials = np.zeros_like(n)
        errors = np.zeros(n.shape, float)
        for same, opposite in ((self.zero, self.two), (self.two, self.zero)):
            single = (n > minimum) & (same == n - 1)
            trials += np.where((n > minimum) & (same == n), n, single)
            errors += np.where(single, opposite + .5 * self.one, 0.)
        return trials, errors


def reference_counts(dosages):
    """Count unphased dosages in a profile-by-marker matrix. Code 3 is missing.

    Supply outside profiles only. Unlike the single-allele arrays used in
    pedigree fitting, 2 here means two copies of the first allele.
    """
    data = np.asarray(dosages)
    if (data.ndim != 2 or data.dtype.kind not in "iu"
            or np.any(data < 0) or np.any(data > 3)):
        raise ValueError("Expected a matrix of integer dosages 0, 1, 2 or missing 3")
    return ReferenceCounts(*((data == value).sum(axis=0, dtype=np.int64) for value in range(3)))

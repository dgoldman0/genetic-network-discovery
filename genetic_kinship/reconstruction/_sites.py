"""Likelihood and conditional alleles for three people at a biallelic marker."""
from functools import lru_cache
from itertools import product

import numpy as np


# Each pair of letters identifies the two founder copies carried by the
# parent, contributor A or contributor B. The parent always carries a and b.
ASSIGNMENTS = {
    "none":      ("ab", "cd", "ef"),
    "pa":        ("ab", "ad", "ef"),
    "pb":        ("ab", "cd", "af"),
    "ab":        ("ab", "cd", "cf"),
    "star":      ("ab", "ad", "af"),
    "opposite":  ("ab", "ad", "bf"),
    "a_center":  ("ab", "ad", "df"),
    "b_center":  ("ab", "cd", "ac"),
    "triangle":  ("ab", "ad", "bd"),
    "both_pa":   ("ab", "ab", "ef"),
    "both_pb":   ("ab", "cd", "ab"),
    "both_ab":   ("ab", "cd", "cd"),
    "both_pa_b": ("ab", "ab", "af"),
    "both_pb_a": ("ab", "ad", "ab"),
    "both_ab_p": ("ab", "ad", "ad"),
    "both_all":  ("ab", "ab", "ab"),
}
STATES = tuple(ASSIGNMENTS)
PRIOR = np.array([.9/9]*9 + [.1/7]*7)
PAIR_PRIOR = np.bincount([len(set(p) & set(a)) for p, a, b in ASSIGNMENTS.values()], weights=PRIOR)
PAIR = [STATES.index(s) for s in ("none", "pa", "both_pa")]
# Evaluate both single-contributor alternatives with the joint fit. Each
# has its own three-state path and uses only the indicated contributor.
VIEWS = (slice(0, 16), slice(16, 19), slice(19, 22))


@lru_cache(maxsize=8)
def _coefficients(error):
    """Build a small lookup once per error rate, independent of the reference."""
    calls = np.array(list(product(range(4), repeat=3)))
    founders = np.array(list(product((0, 1), repeat=6)))
    # Group the 64 assignments by the number of first alleles. Marginalize
    # unused founder labels too, giving all states the same degree.
    bucket = np.eye(7)[founders.sum(axis=1)]
    terms = np.column_stack((np.ones(64), founders[:, :2]))
    basis = (bucket[:, :, None] * terms[:, None, :]).reshape(64, 21)
    channel = np.array([[1-error, .5, error], [.5, .5, .5],
                        [error, .5, 1-error], [1., 1., 1.]])
    allele = dict(zip("abcdef", founders.T))
    joint = np.zeros((64, 8, len(STATES), 4))
    for state, labels in enumerate(ASSIGNMENTS.values()):
        likelihood = np.ones((64, 64))
        for draw, (a, b) in zip(calls.T, labels):
            dosage = allele[a] + allele[b]
            likelihood *= channel[draw[:, None], dosage]
        coef = (likelihood @ basis).reshape(64, 7, 3)
        # Sum both outcomes of the seventh draw for likelihood and parental
        # copies. Keep only outcome 1 for the other parent's conditional mean.
        joint[:, :-1, state, :3] = coef
        joint[:, 1:, state, :3] += coef
        joint[:, 1:, state, 3] = coef[:, :, 0]
    parent, a, b = calls.T
    singles = joint[:, :, PAIR, :]
    table = np.concatenate((joint, singles[16*parent + 4*a + 3],
                            singles[16*parent + 4*b + 3]), axis=2)
    table.flags.writeable = False
    return table


def conditional(reference, donors):
    """Return all 22 state likelihoods and three conditional first moments per state."""
    values = np.full((donors.shape[1], 22*4), np.nan)
    code = 16*donors[0] + 4*donors[1] + donors[2]
    for active in (reference.eligible & ~reference.integrated, reference.integrated):
        indices = np.flatnonzero(active)
        if not indices.size:
            continue
        table = _coefficients(float(reference.error[indices[0]])).reshape(64, 8, -1)
        # Use one matrix product per distinct observation pattern. This
        # avoids gathering a full copy of the coefficient table per marker.
        order = indices[np.argsort(code[indices], kind="stable")]
        stops = np.bincount(code[indices], minlength=64).cumsum()
        start = 0
        for pattern, stop in enumerate(stops):
            if stop > start:
                ix = order[start:stop]
                values[ix] = reference.moments[ix] @ table[pattern]
                start = stop
    values = values.reshape(-1, 22, 4)
    likelihood = values[:, :, 0]
    if not np.all(likelihood[reference.eligible] > 0):
        raise ArithmeticError("Zero likelihood for the supplied observations")
    values[:, :, 1:] /= likelihood[:, :, None]
    return likelihood, values[:, :, 1:]

"""Pairwise autosomal evidence for zero, one or two copies shared by descent."""
import numpy as np


def cotterman_log_ratios(first, second, frequency, *, error, frequency_floor, ratio_floor):
    """Return an (n, 3) array of natural log ratios for 0, 1 or 2 shared copies.

    Align the same n biallelic markers and counted alleles in both (n, 3)
    arrays of posterior probabilities for dosages 0, 1 and 2. Omit missing
    sites. Each row must sum to one within 1e-6 and is used as supplied.
    For a likelihood interpretation, both posteriors must use independent
    Hardy-Weinberg priors at the supplied, clipped allele frequencies.

    The reference column is zero. Mix each shared genotype distribution
    with the independent distribution in proportion to error in [0, 1].
    Clip frequencies symmetrically at frequency_floor in (0, 0.5). Apply
    ratio_floor in (0, 1] to both the independent genotype probabilities
    in the denominator and the weighted ratios before taking logs.
    Each row describes one site. No linkage or relationship prior is fitted.
    """
    arrays = (first, second, frequency)
    if any(np.ma.isMaskedArray(v) or np.asarray(v).dtype.kind not in "fiu" for v in arrays):
        raise ValueError("Expected real, unmasked probabilities")
    first, second, frequency = (np.asarray(v, dtype=float) for v in arrays)
    settings = (error, frequency_floor, ratio_floor)
    if any(not np.isscalar(v) or np.asarray(v).dtype.kind not in "fiu" for v in settings):
        raise ValueError("Expected scalar error and floors")
    error, frequency_floor, ratio_floor = map(float, settings)
    if (frequency.ndim != 1 or not len(frequency) or not np.isfinite(frequency).all()
            or np.any((frequency < 0) | (frequency > 1)) or not 0 <= error <= 1
            or not 0 < frequency_floor < .5 or 1 - frequency_floor == 1
            or not 0 < ratio_floor <= 1):
        raise ValueError("Invalid frequencies or mixture parameters")
    for gp in (first, second):
        if (gp.shape != (len(frequency), 3) or not np.isfinite(gp).all()
                or np.any((gp < 0) | (gp > 1))
                or not np.allclose(gp.sum(axis=1), 1., atol=1e-6, rtol=0)):
            raise ValueError("Expected normalized posterior triples in dosage order")
    p = np.clip(frequency, frequency_floor, 1 - frequency_floor)
    q = 1 - p
    g = np.stack((q*q, 2*p*q, p*p), axis=1)
    independent = g[:, :, None] * g[:, None, :]
    # With one shared draw, the two remaining alleles are independent.
    one = np.zeros_like(independent)
    one[:, 0, 0], one[:, 2, 2] = q**3, p**3
    one[:, 0, 1] = one[:, 1, 0] = q*q*p
    one[:, 1, 2] = one[:, 2, 1] = p*p*q
    one[:, 1, 1] = p*q
    two = np.zeros_like(independent)
    two[:, range(3), range(3)] = g
    weights = first[:, :, None] * second[:, None, :]
    result = np.zeros_like(g)
    for k, joint in enumerate((one, two), 1):
        ratio = ((1-error)*joint + error*independent) / np.maximum(independent, ratio_floor)
        result[:, k] = np.log(np.maximum((weights*ratio).sum(axis=(1, 2)), ratio_floor))
    return result

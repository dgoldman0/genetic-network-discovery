"""Diploid genotype and read mismatch summaries shared by read analyses."""
import numpy as np


def genotype(a, b):
    """First-allele count. Missing calls have value -1. Inputs are read counts."""
    d = a+b
    log_good, log_error = np.log(.99), np.log(.01)
    ll = np.column_stack((b*log_good+a*log_error, d*np.log(.5), a*log_good+b*log_error))
    best = ll.argmax(axis=1).astype(np.int8)
    ll.sort(axis=1)
    best[(d < 6) | (ll[:, 2]-ll[:, 1] < np.log(20))] = -1
    return best


def components(a, b, read_difference):
    """Partition read mismatch and separately count the diploid genotype combinations."""
    def within(sample):
        # Sampling two different reads without replacement corrects for finite depth.
        return 2.*sample.a*sample.b / (sample.depth.astype(float)*np.maximum(1, sample.depth-1)).clip(min=1)
    x, y = within(a), within(b)
    h1, h2 = a.g == 1, b.g == 1
    return dict(between=read_difference, within_left=x, within_right=y,
                residual=read_difference-(x+y)/2, het_left=h1, het_right=h2,
                one_het=h1 ^ h2, both_het=h1 & h2, opposite=np.abs(a.g-b.g) == 2)

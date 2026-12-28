"""Independent checks on reference inference, including the two frequency tails."""
from math import comb, prod
import unittest

import numpy as np

from genetic_kinship.reconstruction import FrequencyModel, Prior, jeffreys_prior, prepare
from genetic_kinship.reference import ReferenceCounts, reference_counts


def beta_product(a, b, ones, zeros):
    """Integral of p^ones (1-p)^zeros under a normalized beta density."""
    return (prod(a+i for i in range(ones)) * prod(b+i for i in range(zeros))
            / prod(a+b+i for i in range(ones+zeros)))


class FrequencyTests(unittest.TestCase):
    def test_raw_counts_and_profile_input(self):
        raw = np.zeros((100, 7), dtype=int)
        raw[9:, 0] = 3
        raw[:29, 1] = 3
        raw[:5, 2] = 2
        raw[:95, 3] = 2
        raw[0, 4] = 1
        raw[:, 5] = 2
        raw[0, 5] = 0
        raw[:, 6] = 3
        counts = reference_counts(raw)
        pilot = prepare(counts)
        np.testing.assert_array_equal(pilot.eligible, [0, 0, 1, 1, 0, 0, 0])
        model = FrequencyModel(error=.013, reference_error=.005, drift=.03)
        mixed = prepare(counts, mode="extend", model=model)
        np.testing.assert_array_equal(mixed.integrated, [0, 0, 0, 0, 1, 1, 0])
        np.testing.assert_array_equal(mixed.mean[pilot.common], pilot.mean[pilot.common])
        np.testing.assert_array_equal(mixed.error[mixed.eligible], [.02, .02, .013, .013])
        for mode in ("extend", "integrated"):
            kw = dict(mode=mode, model=model, include_uniform=True)
            ref = prepare(counts, **kw)
            twin = prepare(counts.first, counts.observed, **kw)
            np.testing.assert_array_equal(ref.moments, twin.moments)
            np.testing.assert_array_equal(ref.eligible, [0, 1, 1, 1, 1, 1, 0])
            self.assertTrue(np.isnan(ref.mean[~ref.eligible]).all())
            self.assertTrue(np.all(ref.variance[ref.integrated] > 0))
            with self.assertRaises(ValueError):
                ref.eligible[0] = True

    def test_beta_posterior_known_exactly(self):
        for n in (10, 101, 977, 10000):
            k = np.array([0, .5, 1, 3, n / 2, n-1, n-.5, n])
            mean = (k + .5) / (n + 1)
            for drift in (0., .017, .95):
                ref = prepare(k, np.full(k.shape, n), mode="integrated", include_uniform=True,
                              model=FrequencyModel(reference_error=0, drift=drift))
                np.testing.assert_allclose(ref.mean, mean, rtol=0., atol=1e-13)
                expected = mean*(1-mean) * (drift + (1-drift)/(n+2))
                np.testing.assert_allclose(ref.variance, expected, rtol=0., atol=1e-13)
                if drift == 0:
                    exact = [[beta_product(x+.5, n-x+.5, j, 7-j) for j in range(8)] for x in k]
                    np.testing.assert_allclose(ref.moments, exact, atol=1e-14)

    def test_noisy_reference_by_finite_binomial_expansion(self):
        e = .027
        # Expand both factors of (e + (1-2e)q)^k (e + (1-2e)(1-q))^(n-k).
        for k, n in ((0, 23), (1, 21), (5, 11), (21, 22)):
            def integral(r, s):
                return sum(comb(k, i) * comb(n-k, j) * e**(n-i-j) * (1-2*e)**(i+j)
                           * beta_product(.5, .5, i+r, j+s)
                           for i in range(k+1) for j in range(n-k+1))
            ref = prepare([k], [n], mode="integrated", include_uniform=True,
                          model=FrequencyModel(error=.01, reference_error=e))
            exact = [integral(i, 7-i) / integral(0, 0) for i in range(8)]
            np.testing.assert_allclose(ref.moments[0], exact, rtol=1e-12, atol=1e-15)

    def test_half_draw_convergence_and_reversal(self):
        k = np.array([.5, 1., 3.5, 48., 81.5, 458.5, 976.5])
        n = np.full(k.shape, 977)
        for e in (1e-8, 1e-5, .015, .15):
            def run(x, grid=None):
                model = FrequencyModel(reference_error=e, drift=.023, prior=grid)
                return prepare(x, n, mode="integrated", model=model).moments
            coarse = run(k)
            fine = run(k, jeffreys_prior(80, reference_error=e))
            np.testing.assert_allclose(coarse, fine, rtol=0, atol=1e-13)
            np.testing.assert_allclose(coarse, run(n-k)[:, ::-1], rtol=0, atol=1e-13)

    def test_point_mass_endpoints_and_impossible_counts(self):
        data = Prior([0, .4, 1], [2, 0, 3])
        model = FrequencyModel(reference_error=0., prior=data, drift=.02)
        opts = dict(mode="integrated", model=model, include_uniform=True)
        ref = prepare([0, 10], [100, 10], **opts)
        np.testing.assert_allclose(ref.mean, [0, 1])
        with self.assertRaisesRegex(ValueError, "prior mass"):
            prepare([1], [20], **opts)

    def test_invalid_parameters(self):
        for kwargs in (dict(error=0), dict(error=.5), dict(error=1e-120),
                       dict(reference_error=-.01), dict(error=True),
                       dict(drift=1), dict(drift=-1), dict(drift=np.nan), dict(prior=[.3]),
                       dict(log_cap=0), dict(log_cap=np.inf)):
            with self.assertRaises(ValueError):
                FrequencyModel(**kwargs)
        for q, w in (([], []), ([.5], [0]), ([0, 1], [1, -2]), ([np.inf], [1]), ([.1], [1, 2])):
            with self.assertRaises(ValueError):
                Prior(q, w)
        for k, n in (([0], [0.]), ([.1], [1]), ([1], [-1]), ([1], [0]), ([-1], [5]),
                     ([np.nan], [2]), ([1, 2], [3]), ([[2]], [[3]]), ([True], [3])):
            with self.assertRaises(ValueError):
                prepare(k, n)
        for kwargs in (dict(mode="typo"), dict(mode="extend"), dict(model=FrequencyModel()),
                       dict(include_uniform=True), dict(mode="integrated", model=1)):
            with self.assertRaises(ValueError):
                prepare([1], [50], **kwargs)
        with self.assertRaises(ValueError):
            prepare(ReferenceCounts([0], [0], [-1]))

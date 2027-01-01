"""Check site likelihoods against independent founder enumeration."""
from itertools import product
import unittest

import numpy as np

from adaptive_kinship.diploid import cotterman_log_ratios


class Likelihood(unittest.TestCase):
    def score(self, a, b, f=.5, eps=.005):
        return cotterman_log_ratios([a], [b], [f], error=eps, frequency_floor=.02, ratio_floor=1e-12)[0]

    def test_founder_enumeration(self):
        # For each copy count, enumerate all independent founder draws.
        for p in (.02, .27, .5, .98):
            expected = np.zeros((3, 3, 3))
            for n in range(3):
                for draw in product((0, 1), repeat=4-n):
                    i, j = sum(draw[:2]), sum(draw[-2:])
                    expected[n, i, j] += p**sum(draw) * (1-p)**draw.count(0)
            for i, j in product(range(3), repeat=2):
                for e in (0., .002, .005, .01, 1.):
                    wanted = (1-e) * expected[:, i, j]/expected[0, i, j] + e
                    got = self.score(np.eye(3)[i], np.eye(3)[j], p, e)
                    np.testing.assert_allclose(got, np.log(np.maximum(wanted, 1e-12)), atol=1e-12)

    def test_uninformative_partial_and_opposite(self):
        prior = [.25, .5, .25]
        np.testing.assert_allclose(self.score(prior, prior), 0, atol=1e-14)
        partial = self.score([.9, .1, 0], [.1, .9, 0])
        self.assertGreater(partial[1], partial[2])
        opposite = self.score([1, 0, 0], [0, 0, 1], eps=.01)
        np.testing.assert_allclose(opposite[1:], np.log(.01))
        self.assertTrue((opposite[1:] < 0).all())
        for bad in ([0, 0, 0], [1, 0, np.nan], [0, 1], [1.1, -.1, 0]):
            with self.assertRaises(ValueError):
                self.score(bad, prior)
        with self.assertRaises(ValueError):
            self.score(prior, prior, eps=1.1)

    def test_batch_orientation_floors_and_missing_sites(self):
        a, b = np.array([[1., 0, 0], [.02, .7, .28]]), np.array([[0., 0, 1], [.4, .1, .5]])
        settings = dict(error=0., frequency_floor=.05, ratio_floor=1e-9)
        result = cotterman_log_ratios(a, b, [0., .76], **settings)
        self.assertEqual(result.shape, (2, 3))
        np.testing.assert_allclose(result[0], [0, np.log(1e-9), np.log(1e-9)])
        flipped = cotterman_log_ratios(b[:, ::-1], a[:, ::-1], [1., .24], **settings)
        np.testing.assert_allclose(result, flipped, atol=1e-14)
        np.testing.assert_allclose(result, cotterman_log_ratios(a, b, [.05, .76], **settings))
        for freq in ([0.], [-.1, .5], [np.nan, .4], [[.4, .4]]):
            with self.assertRaises(ValueError):
                cotterman_log_ratios(a, b, freq, **settings)
        for change in (dict(error=[.1]), dict(frequency_floor=.5), dict(ratio_floor=0)):
            with self.assertRaises(ValueError):
                cotterman_log_ratios(a, b, [.5, .5], **(settings | change))
        with self.assertRaises(ValueError):
            cotterman_log_ratios(np.ma.masked_equal(a, 0), b, [.5, .5], **settings)

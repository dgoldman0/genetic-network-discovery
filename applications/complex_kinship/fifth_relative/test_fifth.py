"""Check the maternal constraint, linked likelihoods and simulation coupling."""
from fractions import Fraction
import unittest
from unittest.mock import patch

import numpy as np

from simulate import (Comparison, N, PEOPLE, SEED, TRUTH, fifth, generate, histories,
                      marker_map, observations)
from copies import partitions
from genetic_kinship.diagnostic import likelihoods
from genetic_kinship.reporting import assess


class FifthRelative(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.models = list(histories())
        cls.small = Comparison(PEOPLE, [h for h, _, _ in cls.models])
        cls.large = Comparison(PEOPLE+("H",), [g for _, g, _ in cls.models])

    def test_exact_sharing(self):
        self.assertEqual(len(self.models), 14)
        predicted = dict(brothers=Fraction(1, 8), son=Fraction(1, 16), father=0,
                         LRL_=0, LRL_0=Fraction(1, 8))
        for h, g, _ in self.models:
            self.assertIn(("H", "D"), g.edges)
            if h.name in predicted:
                weights = partitions(g.edges, "ABCDH")
                for i, expected in ((0, predicted[h.name]), (3, Fraction(1, 4))):
                    self.assertEqual(sum(p for k, p in weights.items() if k[i] == k[4]), expected)

    def test_integrating_out_h_preserves_each_linked_score(self):
        data = dict(people=PEOPLE, chrom=np.array([1, 1, 1, 2]), cm=np.array([0., .2, 9., 0.]),
                    ones=np.array([10, 12, 8, 19]), zeros=np.array([15, 9, 12, 13]),
                    tv=np.ones(4, bool),
                    calls=np.array([[1, 1, 0, 0], [1, 0, 1, 2], [0, 1, 1, 0], [1, 0, 0, 1]]))
        expected = self.small.fit(data)[0]["all"].contributions
        extended = dict(data, people=PEOPLE+("H",), calls=np.column_stack((data["calls"], [2]*4)))
        self.assertEqual(assess(self.large.fit(extended)[0]).status, "insufficient_data")
        # The public fit withholds scores for an unobserved person. Test the kernel directly.
        actual = likelihoods(self.large._forward, extended, extended["calls"], np.arange(4),
                             kernel=self.large._kernel)
        np.testing.assert_allclose(actual, [expected[k] for k in self.large.names],
                                   rtol=0, atol=1e-9)

    def test_fifth_column_uses_original_founders_and_keeps_masks(self):
        data = marker_map()
        for index, truth in enumerate(TRUTH):
            # Capture draws as the unmodified four-person generator uses them.
            founders = []
            class Recorded(np.random.Generator):
                def beta(self, *args):
                    self.frequency = super().beta(*args)
                    return self.frequency

                def random(self, size):
                    result = super().random(size)
                    if size == (2, N):
                        founders.append(result < self.frequency)
                    return result

            with patch.object(np.random, "Generator", Recorded):
                calls, uniform = generate(data, truth, 1)
            rng = np.random.Generator(np.random.PCG64([SEED, index, 1, 5]))
            if truth in ("brothers", "father"):
                h = founders[2]
            else:
                original = Recorded(np.random.PCG64([SEED, index, 1]))
                frequency = original.beta(data["ones"]+.5, data["zeros"]+.5)
                h = [founders[1][1], rng.random(N) < frequency]
            expected = np.where(rng.integers(2, size=N), h[1], h[0])
            expected ^= rng.random(N) < .005
            mother, retain = fifth(data, truth, 1)
            np.testing.assert_array_equal(mother, expected)
            np.testing.assert_array_equal(retain, rng.random(N))
            for mask, (four, five) in observations(data, truth, 1):
                np.testing.assert_array_equal(four["calls"], np.where(uniform < mask/100, calls, 2))
                np.testing.assert_array_equal(four["calls"], five["calls"][:, :4])
                keep = (four["calls"] < 2).sum(axis=1) >= 2
                np.testing.assert_array_equal(five["calls"][:, 4],
                                              np.where(keep & (retain < mask/100), mother, 2))


if __name__ == "__main__":
    unittest.main()

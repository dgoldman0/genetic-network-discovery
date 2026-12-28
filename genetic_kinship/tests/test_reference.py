"""Check reference counts against direct enumeration of draws and withheld profiles."""
from itertools import combinations, product
import unittest

import numpy as np

from genetic_kinship.reference import reference_counts


class ReferenceTests(unittest.TestCase):
    def test_draws_and_pairs(self):
        codes = np.array(list(product(range(4), repeat=5)), dtype=np.uint8)
        counts = reference_counts(codes.T)
        pairs, errors = counts.pair_counts()
        for j, marker in enumerate(codes):
            p = [int(d) / 2 for d in marker if d != 3]
            self.assertEqual(counts.observed[j], len(p))
            self.assertEqual(counts.first[j], sum(p))
            self.assertEqual(counts.smoothed[j], (sum(p) + .5) / (len(p) + 1))
            self.assertEqual(counts.minor[j], min(sum(p), len(p) - sum(p)))
            minority = [x if sum(p) <= len(p)/2 else 1-x for x in p]
            self.assertEqual(counts.minor_profiles[j], sum(x > 0 for x in minority))
            mismatches = [a*(1-b) + (1-a)*b for a, b in combinations(p, 2)]
            self.assertEqual(pairs[j], len(mismatches))
            self.assertEqual(errors[j], sum(mismatches))

    def test_leave_one_out(self):
        codes = np.array(list(product(range(4), repeat=5)), dtype=np.int8)
        counts = reference_counts(codes.T)
        for minimum in (1, 2, 4, 5):
            trials, errors = counts.uniform_holdouts(minimum)
            for j, marker in enumerate(codes):
                p = [int(d) / 2 for d in marker if d != 3]
                expected = []
                for i, held in enumerate(p):
                    ref = p[:i] + p[i+1:]
                    if len(ref) >= minimum and (set(ref) == {0} or set(ref) == {1}):
                        expected.append(abs(held - ref[0]))
                self.assertEqual(trials[j], len(expected))
                self.assertEqual(errors[j], sum(expected))

    def test_width_and_invalid_inputs(self):
        counts = reference_counts(np.zeros((1000, 1), np.uint8))
        self.assertEqual(counts.pair_counts()[0][0], 499500)
        self.assertEqual(counts.uniform_holdouts(10)[0][0], 1000)
        for bad in ([1], [[4]], [[-1]], [[1.5]], [[True]], [[[0]]]):
            with self.assertRaises(ValueError):
                reference_counts(bad)
        for bad in (-1, 0, 1.5, True):
            with self.assertRaises(ValueError):
                counts.uniform_holdouts(bad)

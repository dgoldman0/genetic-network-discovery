"""Synthetic controls for reference-only census rules."""
from itertools import combinations
import unittest

import numpy as np

from applications.atlas.census import PARTS, classify, present, site_pairs, summarize, windows
from genetic_kinship.reference import reference_counts


class CensusTests(unittest.TestCase):
    def test_reference_thresholds_and_allele_reversal(self):
        # Profiles observed, dosage-two profiles, heterozygotes.
        sizes = [(9, 4, 0), (10, 0, 0), (29, 1, 0), (30, 1, 0),
                 (74, 1, 0), (75, 1, 0), (100, 1, 0), (101, 1, 0), (101, 0, 2)]
        data = np.full((101, len(sizes)), 3)
        for j, (n, two, one) in enumerate(sizes):
            data[:n, j] = 0
            data[:two, j] = 2
            data[two:two+one, j] = 1
        for matrix in (data, np.where(data == 3, 3, 2 - data)):
            masks = classify(reference_counts(matrix))
            for name, expected in dict(low_count=[0], uniform=[1], common=[2],
                                       one_to_five=[3, 4, 5, 6], below_one=[7, 8],
                                       repeated=[8], in_range=[3, 4]).items():
                self.assertEqual(np.flatnonzero(masks[name]).tolist(), expected)

    def test_presence_only(self):
        packed = np.arange(256, dtype=np.uint8).reshape(-1, 1)
        expected = np.array([[int(c) != 3 for c in np.base_repr(i, 4).zfill(4)] for i in range(256)])
        np.testing.assert_array_equal(present(packed, np.arange(256), np.arange(4)), expected)

        # All observed alleles can change without affecting any set of targets.
        coords = {1: np.array([[0, 7, 8, 15, 16, 23, 24], range(7)])}
        case = dict(chrom=1, midpoint=12, order=[0, 1, 2, 3])
        for dosage in range(3):
            packed = np.full((4, 2), 85 * dosage, np.uint8)
            packed[1, 0] |= 15  # parent missing at the two central columns
            packed[0, 1] |= 48  # child missing on the right
            cols, targets, *_ = windows(case, coords, packed)
            self.assertEqual([cols[mask].tolist() for mask in targets], [[0, 1], [2, 3], [4]])

    def test_within_and_between(self):
        data = np.array([[1, 3, 0], [0, 1, 3], [2, 2, 3], [2, 3, 3], [1, 0, 3]])
        sites = [[0, 1], [2, 3, 4]]
        actual = site_pairs(data, sites)
        for j in (0, 1):
            mismatch = [[], []]
            for a, b in combinations(np.flatnonzero(data[:, j] != 3), 2):
                p, q = data[[a, b], j] / 2.
                different = (a < 2) != (b < 2)
                mismatch[int(different)].append(p*(1-q) + q*(1-p))
            for errors, rates in zip(mismatch, actual):
                self.assertEqual(len(rates), 2)
                self.assertEqual(np.mean(errors), rates[j])

    def test_coverage_requires_both_flanks_and_counts_shared_groups(self):
        rows = []
        for i, (group, n, left, right) in enumerate([(0, 20, 20, 20), (0, 18, 20, 20),
                                                      (1, 19, 20, 20), (2, 20, 17, 20),
                                                      (3, 20, 20, 17)]):
            for part, count in zip(PARTS, (left, n, right)):
                rows.append(dict(case=i, group=group, cohort="other", pilot=int(i == 0),
                                 part=part, low_count=0, common=count, one_to_five=1,
                                 below_one=1, uniform=1, repeated=1, in_range=1))
        coverage, bands = summarize(rows)
        by_rule = {r["rule"]: r for r in coverage}
        self.assertEqual([r["children"] for r in bands], [5, 1, 2, 2])
        variable = by_rule["add_all_variable"]
        self.assertEqual(variable["new_groups"], 1)
        self.assertEqual(variable["additional_in_old_groups"], 1)
        self.assertEqual(by_rule["ceiling"]["children"], 5)
        with self.assertRaises(ValueError):
            summarize(rows[:-1])

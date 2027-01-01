"""Intersections of synthetic scans on one genetic map."""
from decimal import Decimal
from itertools import product
import unittest

import numpy as np

from adaptive_kinship.regional_segments import intersect_tracks


class TrackIntersections(unittest.TestCase):
    def test_common_stretch_across_every_scan(self):
        scans = [[(2, 1, 25), (3, 8, 23)], [(2, 4, 22), (3, 6, 21)],
                 [(2, 7, 24), (3, 8, 24)], [(2, 3, 20)]]
        self.assertEqual(intersect_tracks(scans, minimum=13), [(2, 7, 20)])
        self.assertEqual(intersect_tracks(scans, minimum=13.01), [])

    def test_neighboring_matches_are_insufficient(self):
        scans = [[(2, x, x + 20)] for x in (0, 10, 20)]
        self.assertEqual(intersect_tracks(scans[:2], minimum=10), [(2, 10, 20)])
        self.assertEqual(intersect_tracks(scans[1:], minimum=10), [(2, 20, 30)])
        self.assertEqual(intersect_tracks(scans, minimum=10), [])
        for last in ([], [(2, 20, 40)], [(3, 0, 20)]):
            self.assertEqual(intersect_tracks([scans[0], last], minimum=1), [])

    def test_preserve_combinations_in_input_order(self):
        scans = [[(3, 0, 20), (2, 1, 18), (3, 0, 20)],
                 [(2, 0, 20), (3, 1, 13), (3, 8, 21)],
                 [(3, 6, 19), (2, 1, 18), (2, 23, 25)]]
        expected = []
        for spans in product(*scans):
            chroms, starts, ends = zip(*spans)
            if len(set(chroms)) == 1 and min(ends) - max(starts) >= 5:
                expected.append((chroms[0], max(starts), min(ends)))
        self.assertEqual(intersect_tracks(map(iter, scans), minimum=5), expected)

    def test_unrounded_signed_endpoints_and_caller_arithmetic(self):
        scans = [[(1, -0.125, 10)], [(1, -0.011, 8.004)]]
        self.assertEqual(intersect_tracks(scans, minimum=8), [(1, -0.011, 8.004)])
        self.assertEqual(intersect_tracks(scans, minimum=8.016), [])
        exact = (1, Decimal("4.08"), Decimal("16.08"))
        binary = (1, 4.08, 16.08)
        self.assertEqual(intersect_tracks([[exact], [exact]], minimum=12), [exact])
        self.assertEqual(intersect_tracks([[binary], [binary]], minimum=12), [])

    def test_fixed_width_coordinates(self):
        span = (np.int64(2), np.int8(-80), np.int8(80))
        self.assertEqual(intersect_tracks([[span], [span]], minimum=160), [(2, -80, 80)])

    def test_validate_all_tracks_and_minimum(self):
        for tracks in ([], [[]]):
            with self.assertRaises(ValueError):
                intersect_tracks(tracks, minimum=1)
        for minimum in (0, -1, float("inf"), float("nan"), True, "5"):
            with self.assertRaises(ValueError):
                intersect_tracks([[], []], minimum=minimum)
        for span in ((0, 0, 5), (True, 0, 5), (1.5, 0, 5), (1, 3, 3), (1, 3, 2),
                     (1, 0, float("inf")), (1, float("nan"), 2), (1, None, 4)):
            with self.assertRaises(ValueError):
                intersect_tracks([[], [span]], minimum=1)


if __name__ == "__main__":
    unittest.main()

"""Reference marker priorities, fixed-window recurrence and empty-panel output."""
import ctypes as ct
from pathlib import Path
import tempfile
import unittest

import numpy as np

from adaptive_kinship.panels import read
from adaptive_kinship.stability import compile_priority, export, pointer, seed, summarize
from adaptive_kinship.stability_rules import DRAWS, frequencies


def permutation(n, state):
    mask = 2**64-1
    order = list(range(n))
    for last in range(n-1, 0, -1):
        while True:
            state = (state+0x9e3779b97f4a7c15) & mask
            z = ((state ^ (state >> 30))*0xbf58476d1ce4e5b9) & mask
            z = ((z ^ (z >> 27))*0x94d049bb133111eb) & mask
            x = z ^ (z >> 31)
            if x >= 2**64 % (last+1):
                break
        j = x % (last+1)
        order[last], order[j] = order[j], order[last]
    return order


def greedy(cm, order):
    kept = []
    for i in order:
        if all(abs(cm[i]-cm[j]) >= .035 for j in kept):
            kept.append(i)
    return sorted(kept)


class Priorities(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.select = compile_priority(tmp.name)

    def draw(self, cm, state):
        base = np.array(greedy(cm, range(len(cm))), dtype=np.int32)
        kept, control = np.empty((2, len(cm)), np.int32)
        n = self.select(len(cm), cm.ctypes.data_as(ct.POINTER(ct.c_double)), .035,
                        state, len(base), pointer(base), pointer(kept), pointer(control))
        if n < 0:
            raise ValueError("Unsorted map")
        expected = greedy(cm, permutation(len(cm), state))
        self.assertEqual(kept[:n].tolist(), expected)
        self.assertEqual(control[:n].tolist(), sorted(
            base[i] for i in permutation(len(base), state ^ (1 << 63))[:n]))
        self.assertTrue(np.all(np.diff(cm[kept[:n]]) >= .035))
        self.assertTrue(np.all(np.diff(cm[control[:n]]) >= .035))
        return tuple(kept[:n])

    def test_priority_and_density(self):
        cm = np.r_[0., 0., .035, .07, .071, np.arange(.11, 3, .009)]
        draws = [self.draw(cm, seed(k, "all", 22)) for k in range(1, 21)]
        self.assertEqual(len(set(draws)), 20)
        self.assertEqual(self.draw(cm, seed(1, "all", 22)), draws[0])
        self.assertEqual(len({seed(k, mode, c) for c in range(1, 23) for mode in ("all", "tv")
                              for k in range(1, 21)}), 880)

    def test_boundary_and_invalid_map(self):
        self.assertEqual(self.draw(np.array([0., .035, .07]), 1), (0, 1, 2))
        self.assertEqual(len(self.draw(np.zeros(30), 5)), 1)
        with self.assertRaises(ValueError):
            self.draw(np.array([.1, 0.]), 17)


class Votes(unittest.TestCase):
    def test_no_patchwork(self):
        # A different majority at each end, with only two draws covering the full interval.
        original = [(1, 1000, 2200)]
        runs = [[(1, 0, 1600)]]*9+[[(1, 1600, 3400)]]*9+[original]*2
        tally, tracks = frequencies(original, runs)
        self.assertEqual((tally["votes"], tally["passes"]), (2, 20))
        self.assertEqual(tracks, [dict(chrom=1, intervals="0.00:10.00:9,10.00:22.00:11,22.00:34.00:9")])

    def test_exact_start_and_different_chromosomes(self):
        anchor = [(9, 0, 1950)]
        runs = [[(9, 750, 2100)]]*11+[[(9, 751, 2400)]]*4+[[(4, 0, 1950)]]*4+[[]]
        tally, _ = frequencies(anchor, runs)
        self.assertEqual(tally, dict(votes=11, passes=19, window="9:7.50:19.50"))
        self.assertEqual(frequencies(anchor, runs[::-1]), frequencies(anchor, runs))

    def test_moved_or_incomplete(self):
        anchor = [(3, -5, 1300)]
        moved = [[(4, -5, 1300)]]*DRAWS
        self.assertEqual(frequencies(anchor, moved)[0], dict(votes=0, passes=20, window="none"))
        self.assertEqual(frequencies(anchor, [[]]*20), (dict(votes=0, passes=0, window="none"), []))
        with self.assertRaises(ValueError):
            frequencies(anchor, moved[:-1])
        with self.assertRaises(ValueError):
            frequencies(anchor, [[(3, 0, 1300), (3, 1200, 2900)]]*20)

    def test_empty_outputs(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            summary = summarize("panel", "all", [], 100, 90, 0, False)
            export(folder, [], [summary], [dict(study="panel", input_id="test")])
            for name in ("pairs", "draws", "tracks"):
                self.assertEqual(read(folder/(name+".tsv")), [])
            self.assertEqual((summary["direct_joint"], summary["screen_joint"], summary["unscored"]),
                             ("NA", 0, 10))

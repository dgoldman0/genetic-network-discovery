"""Small synthetic checks for the regional mismatch comparison."""
from contextlib import redirect_stdout
import io
import tempfile
from types import SimpleNamespace
import unittest

import numpy as np
from scipy.sparse import csr_matrix

from adaptive_kinship.adaptive import chromosome_multiplier, segment_disposition
from adaptive_kinship.panels import Panel, moments
from adaptive_kinship.regional import _prepare, _select
from adaptive_kinship.regional import compiler, correction, intervals, regional_fit, select, similarity
from adaptive_kinship.regional_segments import overlap, physical


def reference(a, b, family, match):
    """Independent list-based greedy selection with ties in roster order."""
    used = {family[a], family[b]}
    pairs = []
    for index in range(16):
        endpoints = (b, a) if index % 2 else (a, b)
        chosen = []
        scores = []
        for endpoint in endpoints:
            valid = [k for k, v in enumerate(match[endpoint]) if v > 0 and family[k] not in used]
            if not valid:
                return pairs
            k = max(valid, key=lambda j: match[endpoint, j])
            chosen.append(k)
            scores.append(match[endpoint, k])
            used.add(family[k])
        pairs.append((tuple(sorted(chosen)), np.sqrt(scores[0]*scores[1])))
    return pairs


class Regional(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.func = compiler(tmp.name)

    def test_disjoint_peers(self):
        rng = np.random.default_rng(9)
        n = 45
        family = np.arange(n)
        family[1:5] = [0, 2, 2, 2]
        i, j = np.triu_indices(n, 1)
        match = rng.integers(0, 6, size=(n, n)) / 5
        match[3] = 0
        match[4, 2:] = 0
        codes, weights = select(self.func, i, j, family, match)
        for a, b, row, w in zip(i, j, codes, weights):
            expected = reference(a, b, family, match)
            pairs = [divmod(x, n) for x in row[w > 0]]
            self.assertEqual(pairs, [k for k, _ in expected])
            np.testing.assert_allclose(w[w > 0], [v for _, v in expected], rtol=1e-6)
            components = [family[x] for pair in pairs for x in pair]
            self.assertEqual(len(components), len(set(components)))
            self.assertTrue({family[a], family[b]}.isdisjoint(components))
        with self.assertRaises(ValueError):
            select(self.func, i.astype(float), j, family, match)
        with self.assertRaises(ValueError):
            select(self.func, i, j, family+1, match)

    def test_named_rankings_keep_full_donor_pool(self):
        n = 45
        family = np.arange(n)
        family[43] = family[17]
        i = np.array([1, 5, 17])
        j = np.array([44, 17, 44])
        match = np.random.default_rng(2).integers(1, 4, size=(n, n))/4
        full = select(self.func, i, j, family, match)
        recipients = np.union1d(i, j)
        compact = _prepare(i, j, family, match[recipients], recipients)
        self.assertEqual(compact[1].shape, (4, n))
        for direct, named in zip(full, _select(self.func, i, j, family, *compact)):
            np.testing.assert_array_equal(direct, named)
        with self.assertRaisesRegex(ValueError, "Missing recipient"):
            _prepare(i, j, family, match[recipients[1:]], recipients[1:])

    def test_held_chromosomes_do_not_choose_peers(self):
        weights = ((1., 0.), (.5, .5), (.49, .51))
        obj = SimpleNamespace(members=[dict(held=0, idx=i, component=i, weight=x, path=str(k))
                                        for i, row in enumerate(weights) for k, x in enumerate(row)])
        sums = np.zeros((3, 2, 3, 3, 3))
        sums[1:, 0, 0] = np.diag([100, 25, 100])
        components, match = similarity(obj, sums, 0)
        _, selected = similarity(obj, sums, 0, np.array([0, 2]))
        np.testing.assert_array_equal(selected, match[[0, 2]])
        self.assertEqual(match[0, 1], .125)
        self.assertEqual(match[0, 2], 0)
        sums[0] = 1e8
        family, updated = similarity(obj, sums, 0)
        np.testing.assert_array_equal(family, components)
        np.testing.assert_array_equal(updated, match)

    def test_residual_bounds_sparse_windows_and_shrinkage(self):
        peers = csr_matrix([[1., 1., 1., .5, .5, .5], [1., 1., 1., 1., 1., 0.]])
        count = np.full((6, 3), 30)
        count[-1, 1] = 29
        observed = np.tile([0., 0., 30.], (6, 1))
        change, use = correction(peers, count, observed, np.full((6, 3), 10.))
        np.testing.assert_array_equal(use, [[1, 0, 1], [0, 0, 0]])
        d = 2.5*4.5/(500+10*4.5)
        np.testing.assert_allclose(change, [[-d, 0, d], [0, 0, 0]])

    def test_exactly_one_application_and_transversion_fallback(self):
        # Six disjoint peers, each with zero differences and 20 expected per
        # interval. Each interval has too few transversions for a local fit.
        n, size = 14, 240
        g = np.zeros((n, size), dtype=np.uint8)
        g[1, ::4] = 2
        panel = Panel([{}]*n, g, np.repeat([1, 2, 3], 80), np.tile(np.arange(80)/4, 3),
                      np.arange(size) % 2 == 0, np.full(size, .5), np.full(size, .5), 8, [])
        windows, index = intervals(panel)
        self.assertEqual(windows[1:3], [(1, 1, 40, 80), (2, 0, 80, 120)])
        np.testing.assert_array_equal(index, np.repeat(np.arange(6), 40))
        sums = moments(panel)
        result = SimpleNamespace(members=[dict(held=h, idx=i, component=i, weight=1., path="R")
                                          for h in range(3) for i in range(n)],
                                 predictions=np.ones((3, 2, n, n)), variance=np.full((2, n, n), .001),
                                 reason=np.ones((n, n)), score=np.zeros((2, n, n)), ratio=np.ones((2, n, n)))
        result.reason[0, 1] = 0
        with redirect_stdout(io.StringIO()):
            data, _ = regional_fit(panel, sums, result, self.func)
        factor = 1-6*5/(500+6*20)
        np.testing.assert_allclose(data["factor"][0], factor)
        np.testing.assert_allclose(data["factor"][1], 1)
        np.testing.assert_allclose(data["ratio"][:, 0], [.5/factor, 1])
        self.assertAlmostEqual(data["z"][0, 0], (1-.5/factor)/np.sqrt(.7/(120*factor)+.001), places=6)
        g[1, :] = 2
        with redirect_stdout(io.StringIO()):
            changed, _ = regional_fit(panel, moments(panel), result, self.func)
        np.testing.assert_array_equal(changed["factor"], data["factor"])
        self.assertGreater(changed["ratio"][0, 0], 1)

    def test_coordinates_and_intersection(self):
        tracts = [dict(chrom=c, mode=m, start_cm=a, end_cm=b, len_cm=b-a)
                  for c, m, a, b in [(1, "all", 1, 25), (1, "tv", 10, 30), (2, "tv", 1, 25)]]
        self.assertEqual(overlap(tracts), 15)
        panel = SimpleNamespace(cm=np.array([.999, 1.001, 24.996]), bp=np.array([1, 2, 100]))
        rows = physical(panel, {("all", 1): np.array([1, 2])}, tracts[:1], "regional")
        self.assertEqual((rows[0]["start_bp"], rows[0]["end_bp"]), (2, 100))
        with self.assertRaises(ValueError):
            physical(panel, {("all", 1): np.arange(3)}, tracts[:1], "original")

    def test_chromosome_guard_and_identity_hold(self):
        self.assertEqual(chromosome_multiplier([1.05]*7), 1.)
        self.assertEqual(chromosome_multiplier([1.25]*8), 1.15)
        self.assertEqual(chromosome_multiplier([.8]*12), .95)
        self.assertEqual(segment_disposition({}, [.5]*22, .5), "check_identity")


if __name__ == "__main__":
    unittest.main()

"""Independent small examples for population-matched segment comparisons."""
from collections import defaultdict
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

from adaptive_kinship.background import analyze, classify, stats, summary
from adaptive_kinship.background_measures import CAP, load_block, plan
from adaptive_kinship.background_peers import compile_peers, match, profiles, select
from adaptive_kinship.background_reads import describe, load_counts
from adaptive_kinship.panels import digest, write
from adaptive_kinship.stability import recurrent_ticks


def model(families, weights):
    n = len(weights)
    rows = [dict(held=h, idx=i, component=families[h][i], path=str(j), weight=w)
            for h in range(3) for i, u in enumerate(weights) for j, w in enumerate(u)]
    return SimpleNamespace(overlap=np.full((2, n, n), 5000.), members=rows)


class Comparisons(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.func = compile_peers()

    def test_orientation_and_family(self):
        families = np.tile(np.arange(12), (3, 1))
        families[0, 2] = 0
        families[1, 3] = 2
        families[2, 8] = 7
        result = model(families, [[1, 0], [0, 1]]*6)
        family, sim, depth = profiles(result)
        self.assertEqual(family[0], family[3])  # Transitive across rotations.
        self.assertEqual(sim[0, 1], 0)
        self.assertEqual(depth[0, 1], 1)
        left, right = np.array([(0, 1), (3, 4), (5, 6), (7, 8), (6, 7), (4, 9),
                                (10, 11), (7, 10), (4, 10)]).T
        sites = np.full((2, len(left)), 5000)
        sites[1, 6] = 2499
        selected = match(self.func, [0], range(len(left)), left, right, sites, family, sim)[0]
        self.assertEqual(list(selected[selected >= 0]), [2, 5, 7])
        sites[1, 6] = 2500
        selected = match(self.func, [0], [6], left, right, sites, family, sim)[0]
        self.assertEqual(selected[0], 6)

    def test_greedy_reference(self):
        rng = np.random.default_rng(5119)
        n = 165
        result = model(np.tile(np.arange(n), (3, 1)), rng.uniform(1, 2, (n, 3)))
        result.overlap[0, np.arange(n), np.arange(n)] = rng.integers(4000, 9401, n)
        family, sim, _ = profiles(result)
        i, j = np.triu_indices(n, 1)
        sites = rng.integers(2000, 6000, (2, len(i)))
        targets = [6, 23, 5053]
        actual = match(self.func, targets, range(len(i)), i, j, sites, family, sim)
        for t, k in enumerate(targets):
            candidates = []
            for q, (x, y) in enumerate(zip(i, j)):
                common = max(sim[i[k], x]*sim[j[k], y], sim[i[k], y]*sim[j[k], x])
                a, b = [min(v[k], v[q])/max(v[k], v[q]) for v in sites]
                if common and min(a, b) >= .5:
                    candidates.append((-common*np.sqrt(a*b), q))
            expected, used = [], {i[k], j[k]}
            for _, q in sorted(candidates):
                if not used.intersection([i[q], j[q]]):
                    expected.append(q)
                    used.update([i[q], j[q]])
            self.assertEqual(len(actual[t]), 64)
            self.assertEqual(list(actual[t]), expected[:64])

    def test_hold_out_edges_and_identity(self):
        result = model(np.tile(np.arange(12), (3, 1)), [[1]]*12)
        x = np.arange(0, 12, 2)
        records = {k: dict(original="check_identity" if k == 2 else "genome") for k in range(6)}
        rows, _, _ = select(self.func, np.array([0]), x != 8, x == 2, records, result, dict(i=x, j=x+1))
        self.assertEqual([r[r >= 0].tolist() for r in rows], [[3, 5], [3, 5], [1, 3, 5]])

    def test_sampling(self):
        p = SimpleNamespace(rows=[dict(genetic_id=k) for k in "ABC"])
        n = 2*CAP
        data = dict(i=np.zeros(n), j=np.arange(1, n+1), z=np.zeros((2, n)), trigger=np.zeros(n, bool))
        sample = plan(p, data)[0]
        data["z"][:, -1] = (1.5, .5)
        after, route, checks = plan(p, data, [dict(id1="C", id2="A")])
        np.testing.assert_array_equal(after, sample)
        self.assertEqual((sample.sum(), route.sum(), checks.sum()), (CAP, 1, 1))
        self.assertTrue(route[-1] and checks[1])

    def test_support_and_ties(self):
        self.assertEqual(classify(5, 0, 20)["rank"], "NA")
        self.assertEqual(classify(6, 6, 20)["rank"], 1)
        self.assertEqual(classify(18, 0, 20)["exceptional"], 0)
        self.assertEqual(classify(19, 0, 11)["exceptional"], 1)
        self.assertEqual(classify(19, 0, 10)["exceptional"], 0)
        self.assertEqual(classify(38, 1, 20)["exceptional"], 0)
        self.assertEqual(classify(39, 1, 20)["exceptional"], 1)
        self.assertEqual(recurrent_ticks([(1, 100, 1500)], [
            [(1, 300, 1700)], [(1, 301, 1700)], [], [(3, 0, 2000)]]), 1200)
        self.assertEqual(stats(dict(mismatch=np.array([])), np.array([], int))["mismatch"], "NA")
        self.assertEqual(summary("panel", "all", [], 66, 0, True)["automatic"], 0)

    def test_empty_search(self):
        p = SimpleNamespace(rows=[dict(genetic_id=str(i)) for i in range(12)], sources=[])
        result = model(np.tile(np.arange(12), (3, 1)), [[1]]*12)
        data = dict(i=np.array([], int), j=np.array([], int), z=np.empty((2, 0)),
                    trigger=np.zeros(0, bool))
        case = p, result, data, plan(p, data), {}, []
        tables = defaultdict(list)
        with patch("adaptive_kinship.background.public_data", return_value=(case, np.zeros((3, 2, 3, 12, 12)))):
            analyze("panel", SimpleNamespace(exclude=None, benchmark=False), None, self.func, tables)
        self.assertEqual(tables["pairs"], [])
        self.assertEqual(tables["summary"][0]["unscored"], 66)
        self.assertEqual(tables["reference"][0]["peers"], 0)
        self.assertTrue(all(r["stable"] == "NA" for r in tables["contrast"]))

    def test_diagnostic_only(self):
        r = dict(route=0, votes=20, matched_peers=64, matched_exceptional=1, flag=0, automatic=0)
        case = summary("study", "known", [r], 1, 1, True)
        self.assertEqual((case["direct_exceptional"], case["automatic"]), (1, 0))

    def test_checkpoint(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"part.tsv"
            write(path, [dict(index=0, total=0, longest=0, joint=0, passes=0, votes=0, retained=0)])
            path.with_suffix(".sha256").write_text(digest(path))
            self.assertEqual(load_block(path, [0])[0]["index"], 0)
            with self.assertRaises(ValueError):
                load_block(path, [1])
            with path.open("a") as f:
                f.write("changed")
            with self.assertRaises(ValueError):
                load_block(path, [0])

    def test_reads(self):
        ids = dict(study="panel", id1="A", id2="B")
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp)/"map"
            source.write_text("fixture")
            path = Path(tmp)/"counts.npz"
            np.savez(path, snp_sha256=digest(source), genetic_id=["A", "B"], chrom=[1, 1, 2],
                     bp=[10, 20, 10], cm=[1., 2., 2.], tv=[True, False, True],
                     a=[[3, 6, 0], [6, 0, 5]], b=[[3, 0, 6], [0, 6, 0]])
            p = load_counts(path, source)
            self.assertEqual(describe(None, ids, "none"), [])
            self.assertEqual(describe(p, dict(ids, id2="C"), "none"), [])
            genome, tv = describe(p, ids, "none")
            self.assertEqual(genome["sites"], 2)
            self.assertEqual(tv["sites"], 1)
            self.assertAlmostEqual(tv["within_left"], .6)
            self.assertAlmostEqual(tv["between"], .5)
            self.assertAlmostEqual(tv["residual"], .2)
            self.assertAlmostEqual(genome["residual"], .6)
            source.write_text("different")
            with self.assertRaises(ValueError):
                load_counts(path, source)

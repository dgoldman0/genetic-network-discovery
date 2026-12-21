"""Numerical and standalone checks on synthetic observations, with no study inputs."""
from itertools import product
import math
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from genetic_kinship import diagnostic, fit_path, fit_trio, markers, model, pathmodel


def example(n=3):
    return dict(chrom=np.repeat([1, 2], 6), bp=np.tile(np.arange(1, 7), 2),
                cm=np.tile([0., .02, .06, .08, .14, .20], 2),
                calls=np.random.default_rng(41).integers(0, 2, (12, n)),
                tv=np.tile([False, True, True, True, True, False], 2),
                ones=np.full(12, 8), zeros=np.full(12, 9))


class Selection(unittest.TestCase):
    def test_spacing_resets_and_exclusions(self):
        data = example()
        maps = markers.select(data)
        self.assertEqual(maps["all"].tolist(), [0, 2, 4, 5, 6, 8, 10, 11])
        self.assertEqual(maps["tv"].tolist(), [1, 3, 4, 7, 9, 10])
        audit = markers.audit(data, maps)
        self.assertEqual((audit["tv_in_all"], audit["tv_shared"]), (4, 2))
        self.assertEqual(markers.select(data, exclude=(1,))["tv"].tolist(), [7, 9, 10])
        with self.assertRaises(ValueError):
            markers.select(data, exclude=(1, 2))

    def test_eligibility_precedes_spacing(self):
        data = example()
        data["calls"][0, :2] = 2
        data["ones"][1] = 4
        data["zeros"][2] = 1
        data["ones"][2] = 14
        data["calls"][3, 2] = 2
        data["cm"][4:6] = [.13, .13]
        for idx in markers.select(data).values():
            self.assertEqual(idx[idx < 6].tolist(), [3, 4])

    def test_invalid_observations(self):
        for field, value in (("chrom", 0), ("calls", 3), ("cm", np.nan), ("bp", 1), ("cm", -.1)):
            data = example()
            data[field][1] = value
            with self.subTest(field=field, value=value), self.assertRaises(ValueError):
                markers.select(data)
        for n in (2, 7):
            with self.assertRaises(ValueError):
                markers.select(example(n))


class Inheritance(unittest.TestCase):
    def test_trio_forward_against_direct_enumeration(self):
        # Sum all states at each marker and all transitions across a chromosome break.
        family = next(h for h in pathmodel.paths(3) if h.route(0) == "full")
        index, weights = model.states(family)
        n = len(index)
        q = model.transitions([1, 1, 2], [2, 9, 2])
        odds = np.array([[1, .9, 1.2, .7, 1.5], [1, 1.2, 1.4, 1., .8], [1, .7, .85, 1.4, .91]])
        terms = odds @ weights[index].T
        total = 0
        for x, y, z in product(range(n), repeat=3):
            diff = (x ^ y).bit_count()
            pr = q[1]**diff * (1-q[1])**(int(math.log2(n))-diff)
            total += terms[0, x]*terms[1, y]*terms[2, z]*pr/(n*n)
        with TemporaryDirectory() as tmp:
            results = model.fit(model.engine(tmp), odds, q, [family])
        self.assertAlmostEqual(results[family.name], math.log(total), places=6)

    def test_two_recursions_agree_on_all_five_histories(self):
        data = example()
        data["calls"][[1, 4, 6], [1, 0, 2]] = 2
        rows, audit = fit_trio(data)
        tables = fit_path(data)
        self.assertEqual(len(rows), 30)
        self.assertEqual(audit["tv_indices_sha256"], tables["path_markers"][0][0]["tv_indices_sha256"])
        scores = {(r["markers"], r["model"]): r["log_ratio"] for r in rows if r["view"] == "joint"}
        self.assertTrue(all(r["ac"] == 0 for r in rows if r["view"] == "arms"))
        self.assertEqual(len(tables["path_histories"][0]), len(scores))
        for r in tables["path_histories"][0]:
            self.assertAlmostEqual(scores[r["markers"], r["model"]], r["log_ratio"], places=6)
            self.assertAlmostEqual(r["chr1"] + r["chr2"], r["log_ratio"], places=7)
            self.assertEqual(r["chr3"], "NA")

    def test_paths_and_windows(self):
        for size, count in enumerate((5, 12, 28, 64), 3):
            paths = pathmodel.paths(size)
            self.assertEqual(len({h.name for h in paths}), count)
            for start in range(size-2):
                self.assertEqual({h.route(start) for h in paths}, set(pathmodel.ROUTES))
                actual = list(diagnostic.windows(size, start))
                self.assertEqual(actual, [(n, i) for n in range(3, size+1)
                                          for i in range(size-n+1) if i <= start <= i+n-3])
        with self.assertRaises(ValueError):
            list(diagnostic.windows(6, 4))

    def test_missing_data_is_not_an_unrelated_call(self):
        data = example(4)
        data["tv"][:] = False
        data["calls"][:, 3] = 2
        tables = fit_path(data)
        states = {(r["n"], r["markers"]): r["status"] for r in tables["path_assessment"][0]}
        self.assertEqual(states.pop((3, "all")), "review_only")
        self.assertEqual(set(states.values()), {"insufficient_data"})
        self.assertEqual(len(tables["path_histories"][0]), 5)
        rows, _ = fit_trio(dict(data, calls=data["calls"][:, :3]))
        self.assertTrue(all(r["log_ratio"] == "NA" for r in rows if r["markers"] == "tv"))

    def test_reproducible_gene_drops_keep_missingness(self):
        for n in range(3, 7):
            data = example(n)
            data["calls"][1, 1] = 2
            h = pathmodel.paths(n)[0]
            draws = [pathmodel.simulate(h, data, np.random.default_rng(71)) for _ in range(2)]
            np.testing.assert_array_equal(*draws)
            np.testing.assert_array_equal(draws[0] == 2, data["calls"] == 2)
            if n == 3:
                trio = model.simulate(h, data["chrom"], data["cm"], data["ones"], data["zeros"],
                                      data["calls"] < 2, np.random.default_rng(71))
                np.testing.assert_array_equal(trio == 2, data["calls"] == 2)


if __name__ == "__main__":
    unittest.main()

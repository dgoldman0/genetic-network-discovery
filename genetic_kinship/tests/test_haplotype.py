"""Local haplotype mixture controls with no graph or atlas dependency."""
import unittest

import numpy as np

from genetic_kinship.reconstruction.haplotype import (
    fit_multicopy_cluster, loo_multicopy_alleles, score_multicopy_cluster,
)


class HaplotypeTests(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(1717)
        mu = rng.uniform(.15, .85, 144)
        self.args = (np.repeat(np.arange(6), 24), 6, mu, np.full(144, .004), np.arange(144) % 9 == 0)
        self.targets = (rng.random((2, 144)) < mu).astype(np.uint8) * 2
        self.donors = np.repeat(self.targets, 4, axis=0)
        self.donors[rng.random(self.donors.shape) < .2] = 3
        self.fit = fit_multicopy_cluster(self.donors, *self.args)

    def test_mixture_matches_original_numerical_fixture(self):
        np.testing.assert_array_equal(self.fit.labels, [0, 0, 0, 0, 1, 1, 1, 1])
        self.assertAlmostEqual(self.fit.loco_gain, 57.82804356652211, places=10)
        score = score_multicopy_cluster(self.fit, self.donors, self.targets, *self.args)
        np.testing.assert_array_equal(score["copy_sums"].argmax(axis=1), [0, 1])
        np.testing.assert_allclose(score["mix_sum"], [10.62861836, 10.23033278], atol=1e-8)
        pred = loo_multicopy_alleles(self.fit, self.donors, self.targets, *self.args)
        self.assertAlmostEqual(pred["multicopy_loo"].sum(), 138.3609750582383, places=10)
        self.assertAlmostEqual(pred["max_pair_loo"].sum(), 140.3131894330176, places=10)
        self.assertAlmostEqual(pred["consensus"].sum(), 137.80753882237872, places=10)

    def test_target_block_cannot_choose_its_own_donor_or_copy(self):
        profiles = np.stack([np.full(144, p) for p in (.2, .8)])
        def predict(rows):
            return loo_multicopy_alleles(self.fit, self.donors, rows, *self.args,
                                         alternate_profiles=profiles)
        full = predict(self.targets)
        for b in range(6):
            held = self.args[0] == b
            hidden = self.targets.copy()
            hidden[:, held] = 3
            masked = predict(hidden)
            for key in full:
                np.testing.assert_allclose(full[key][:, held], masked[key][:, held], atol=1e-13, rtol=0)

    def test_no_support_and_malformed_inputs(self):
        score = score_multicopy_cluster(self.fit, self.donors, np.full((2, 144), 3), *self.args)
        np.testing.assert_array_equal(score["n_obs"], [0, 0])
        np.testing.assert_allclose(score["mix_sum"], 0, atol=1e-12)
        with self.assertRaises(ValueError):
            fit_multicopy_cluster(self.donors, self.args[0][::-1], *self.args[1:])
        with self.assertRaises(ValueError):
            fit_multicopy_cluster(self.donors.astype(int) - 1, *self.args)
        with self.assertRaises(ValueError):
            loo_multicopy_alleles(self.fit, self.donors, self.targets, *self.args,
                                  alternate_profiles=np.ones((1, 144)))

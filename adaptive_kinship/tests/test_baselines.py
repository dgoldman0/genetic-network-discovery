"""Packed row order, chromosome isolation and binary control checks."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from adaptive_kinship.baselines import (
    auc_score, build_pc_strata, fit_loco_pca, fit_loco_pca_suite, fit_logistic_ridge,
    fit_logistic_ridge_irls, fit_logistic_ridge_prior, permute_within_strata,
    predict_logistic_ridge_prior, project_pca_ridge, project_pca_ridge_masked, sigmoid,
)
from adaptive_kinship.packed import load_packed_panel, unpack_dosage
from adaptive_kinship.panels import digest


class BaselineTests(unittest.TestCase):
    def test_packed_map_order_and_digest(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            roster, markers, matrix = (root / n for n in ("panel.tsv", "markers.snp", "panel.npz"))
            roster.write_text("genetic_id\trole\nA\tPRIMARY\nB\tPRIMARY\n")
            markers.write_text("a 1 .02 20 A C\nb 1 .01 10 C G\nc 1 0 9 A G\n"
                               "d 6 1 25000000 A T\ne 8 1 13000000 G C\n")
            np.savez(matrix, genetic_id=["A", "B"], snp_sha256=digest(markers),
                     packed_mat=np.array([[27, 0], [228, 128]], np.uint8))
            pins = {p.name: dict(bytes=p.stat().st_size, sha256=digest(p)) for p in root.iterdir()}
            packed, rows, tv = load_packed_panel(root, pins)
            self.assertEqual([r["genetic_id"] for r in rows], ["A", "B"])
            self.assertFalse(packed.flags.writeable)
            self.assertEqual(set(tv), {1})
            np.testing.assert_array_equal(tv[1], [[1, 2], [1, 0]])
            np.testing.assert_array_equal(unpack_dosage(packed, [1, 0], [4, 0, 1, 2, 3]),
                                          [[2, 3, 2, 1, 0], [0, 0, 1, 2, 3]])
            with self.assertRaises(ValueError):
                unpack_dosage(packed, [-1], [0])
            roster.write_text("genetic_id\trole\nB\tPRIMARY\nA\tPRIMARY\n")
            with self.assertRaisesRegex(ValueError, "roster order"):
                load_packed_panel(root)
            with self.assertRaisesRegex(ValueError, "digest mismatch"):
                load_packed_panel(root, pins)
            roster.write_text("genetic_id\trole\nA\tPRIMARY\nB\tPRIMARY\n")
            markers.write_text(markers.read_text().replace("A C", "C A"))
            with self.assertRaisesRegex(ValueError, "Marker map"):
                load_packed_panel(root)

    def test_held_chromosome_and_held_rows_do_not_enter_pca(self):
        rng = np.random.default_rng(41)
        raw = rng.integers(0, 256, size=(34, 60), dtype=np.uint8)
        ref = np.arange(30)
        grid = {c: (np.arange(80), np.arange(80) + (c - 1) * 80) for c in (1, 2, 3)}
        suite = fit_loco_pca_suite(raw, grid, ref, grid, n_components=4)
        for c, model in suite.items():
            changed = raw.copy()
            changed[:, (c - 1) * 20:c * 20] = 255
            changed[30:] = 255
            check = fit_loco_pca(changed, grid, ref, exclude_chroms=(c,), n_components=4)
            np.testing.assert_array_equal(model.cols, check.cols)
            np.testing.assert_allclose(model.V, check.V, atol=1e-10)
            scores, cov = project_pca_ridge(changed, [30, 31], model)
            np.testing.assert_array_equal(scores, np.zeros((2, 4)))
            np.testing.assert_array_equal(cov, [0, 0])

    def test_rare_event_calibration_ties_and_strata(self):
        rng = np.random.default_rng(966)
        x = rng.normal(size=(240, 4))
        y = np.zeros(len(x))
        y[x[:, 0].argsort()[-3:]] = 1
        fit = fit_logistic_ridge(x, y)
        self.assertLess(fit.deviance, fit_logistic_ridge(x[:, :0], y).deviance)
        self.assertTrue(np.isfinite(fit.predict(x)).all())
        self.assertEqual(auc_score([1, 0], [.4, .4]), .5)
        self.assertTrue(np.isnan(auc_score([1, 1], [1, 2])))
        labels, movable = build_pc_strata(x, np.arange(len(x)) % 2, rng.random(len(x)))
        shuffle = permute_within_strata(rng, labels)
        self.assertEqual(movable, len(labels))
        np.testing.assert_array_equal(np.sort(shuffle), np.arange(len(x)))
        np.testing.assert_array_equal(labels[shuffle], labels)

    def test_masked_pca_and_irls_prior_logistic(self):
        rng = np.random.default_rng(77)
        raw = rng.integers(0, 256, size=(36, 60), dtype=np.uint8)
        ref = np.arange(30)
        grid = {c: (np.arange(80), np.arange(80) + (c - 1) * 80) for c in (1, 2, 3)}
        model = fit_loco_pca(raw, grid, ref, exclude_chroms=(3,), n_components=4)
        # Unmasked self-projection must match project_pca_ridge identically
        s_plain, c_plain = project_pca_ridge(raw, [30, 31, 32], model)
        s_mask, c_mask = project_pca_ridge_masked(raw, [30, 31, 32], [30, 31, 32], model)
        np.testing.assert_allclose(s_mask, s_plain, atol=1e-12)
        np.testing.assert_allclose(c_mask, c_plain, atol=1e-12)
        # Masking a donor with an all-missing recipient row yields zero score & zero coverage
        raw_miss = raw.copy()
        raw_miss[35, :] = 255
        s_zero, c_zero = project_pca_ridge_masked(raw_miss, [30], [35], model)
        np.testing.assert_array_equal(s_zero, np.zeros((1, 4)))
        np.testing.assert_array_equal(c_zero, [0.0])
        # extra_drop reduces coverage monotonically
        drop = np.zeros((3, len(model.cols)), dtype=bool)
        drop[:, ::2] = True
        _, c_half = project_pca_ridge_masked(raw, [30, 31, 32], [30, 31, 32], model, extra_drop=drop)
        self.assertTrue(np.all(c_half < c_plain))

        # Diagonal-ridge IRLS logistic fit on soft targets
        x = rng.normal(size=(200, 3))
        xd = np.column_stack([np.ones(len(x)), x])
        y_soft = sigmoid(0.8 * x[:, 0] - 0.5 * x[:, 1])
        beta = fit_logistic_ridge_irls(xd, y_soft, np.array([0.0, 1.0, 1.0, 1.0]))
        self.assertGreater(beta[1], 0.4)
        self.assertLess(beta[2], -0.2)
        # Prior-shrunk logistic regression & bounded prediction
        y_bin = (y_soft > 0.5).astype(np.float64)
        b0, coef = fit_logistic_ridge_prior(x, y_bin, prior_p=0.5, lam_coef=2.0)
        preds = predict_logistic_ridge_prior(x, b0, coef, error=0.01)
        self.assertGreater(coef[0], 0.3)
        self.assertTrue(np.all((preds >= 0.01) & (preds <= 0.99)))
        # Degenerate empty/zero-positive case shrinks cleanly toward prior_p
        b0_z, coef_z = fit_logistic_ridge_prior(x[:10], np.zeros(10), prior_p=0.1)
        self.assertTrue(np.all(coef_z == 0.0))
        self.assertLess(float(sigmoid(np.array([b0_z]))[0]), 0.1)

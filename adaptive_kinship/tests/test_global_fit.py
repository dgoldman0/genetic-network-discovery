"""Numerical and reuse checks for the full-panel background."""
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
from scipy.linalg import eigh
from scipy.sparse.linalg import ArpackNoConvergence

from adaptive_kinship import adaptive, hierarchy, hierarchy_kernels, panels
from adaptive_kinship.__main__ import main
from synthetic_panel import fixture
from test_adaptive import sample


def reference_fit(value, weight, membership):
    """Unblocked alternating updates, including the original order of sums."""
    base = np.full_like(value, np.sum(weight*value)/max(1., weight.sum()))
    if membership is not None:
        amount = membership.T @ weight @ membership
    for turn in range(9):
        bound = .12 if turn < 2 else .06
        wr = weight*np.clip(value-base, -bound, bound)
        offset = wr.sum(axis=1)/np.maximum(weight.sum(axis=1), 1.)
        base += .65*(offset[:, None]+offset[None, :])
        if membership is not None:
            wr = weight*np.clip(value-base, -.12, .12)
            change = (membership.T @ wr @ membership)/np.maximum(amount, 1.)
            base += membership @ change @ membership.T
    return np.clip(base, .35, 1.8)


class GlobalFit(unittest.TestCase):
    def test_row_kernels(self):
        rng = np.random.default_rng(41)
        n = 97
        d = rng.uniform(.2, 1.9, (n, n))
        w = rng.random(d.shape)
        w[:2] = 0
        cols = np.arange(4, n, 3)
        votes = rng.uniform(.1, 1., len(cols))
        weights = w[:, cols]*votes
        total = weights.sum(axis=1)
        means = (weights*d[:, cols]).sum(axis=1)/np.maximum(1e-12, total)
        u = rng.random((n, 5))
        u /= u.sum(axis=1, keepdims=True)
        native = hierarchy_kernels._load()
        self.assertIsNotNone(native)
        for lib in (None, native):
            with patch.object(hierarchy, "kernels", return_value=lib):
                for groups in (None, u):
                    np.testing.assert_array_equal(hierarchy.fit(d, w, groups),
                                                  reference_fit(d, w, groups))
                actual = hierarchy._project(d, w, cols, votes)
                np.testing.assert_array_equal(actual, (means, total))
                with self.assertRaisesRegex(ValueError, "peers"):
                    hierarchy._project(d, w, cols+n, votes)

    @patch.object(hierarchy, "DENSE_LIMIT", 32)
    def test_largest_algebraic_and_lower_triangle(self):
        rng = np.random.default_rng(2)
        basis = np.linalg.qr(rng.normal(size=(80, 80)))[0]
        diag = np.linspace(-.01, .01, 80)
        diag[0], diag[-1] = -.08, .04
        matrix = (basis*diag) @ basis.T
        matrix[np.triu_indices(80, 1)] = 10.
        with patch.object(hierarchy, "eigh", side_effect=AssertionError("unexpected fallback")):
            value, vector = hierarchy.leading(matrix)
            self.assertAlmostEqual(value, diag[-1])
            self.assertAlmostEqual(abs(vector @ basis[:, -1]), 1.)
            np.testing.assert_array_equal(hierarchy.leading(matrix)[1], vector)

    @patch.object(hierarchy, "DENSE_LIMIT", 32)
    def test_direct_solver_for_ties_and_iteration_failure(self):
        matrix = np.diag(np.linspace(0., .05, 40))
        vectors = np.eye(40)[:, -2:]
        cases = (dict(return_value=(np.array([.05, .05]), vectors)),
                 dict(return_value=(np.array([.03, .04]), vectors)),
                 dict(side_effect=ArpackNoConvergence("iteration limit", None, None)))
        for case in cases:
            with patch.object(hierarchy, "eigsh", **case), patch.object(hierarchy, "eigh", wraps=eigh) as dense:
                top, vector = hierarchy.leading(matrix)
                dense.assert_called_once()
                self.assertAlmostEqual(top, .05)
                self.assertAlmostEqual(abs(vector[-1]), 1.)

    def test_rotations_match_direct_solver(self):
        rng = np.random.default_rng(9)
        sums = sample(relatives=True, mixed=True).astype(np.float32)
        noise = rng.normal(scale=3., size=sums[:, :, 1].shape)
        sums[:, :, 1] += noise+noise.swapaxes(-1, -2)
        original = sums.copy()
        dense = adaptive.cross_fit(sums)
        with patch.object(hierarchy, "DENSE_LIMIT", 32):
            iterative = adaptive.cross_fit(sums)
        np.testing.assert_array_equal(sums, original)
        for k in ("reason", "flat_trigger"):
            np.testing.assert_array_equal(getattr(dense, k), getattr(iterative, k))
        for k in ("predictions", "variance", "ratio", "score"):
            np.testing.assert_allclose(getattr(dense, k), getattr(iterative, k), atol=1e-11, rtol=0)
        for k in ("members", "nodes", "iterations", "quality"):
            self.assertEqual(getattr(dense, k), getattr(iterative, k))

    def test_reuse_precedes_quality_flags(self):
        with TemporaryDirectory() as tmp:
            cache = Path(tmp)/"data"/"fit.npz"
            sums = sample(relatives=True, mixed=True)
            original = adaptive.cross_fit(sums, cache=cache, panel_key="a")
            signature = panels.digest(cache)
            rows = [dict(genetic_id=str(i), master_id=str(i), damage=str(int(i == 0)))
                    for i in range(sums.shape[-1])]
            adaptive.apply_quality(original, rows)
            self.assertEqual(original.reason[0, 1], 5)
            with patch.object(adaptive, "learn", side_effect=AssertionError("unexpected refit")):
                restored = adaptive.cross_fit(sums, cache=cache, panel_key="a")
                self.assertEqual(restored.reason[0, 1], 0)
                adaptive.apply_quality(restored, rows)
                for name, value in vars(original).items():
                    np.testing.assert_equal(value, getattr(restored, name))
                with self.assertRaisesRegex(ValueError, "different inputs"):
                    adaptive.cross_fit(sums, cache=cache, panel_key="b")
                with patch("adaptive_kinship.fit_cache.IMPLEMENTATION", "other"):
                    with self.assertRaisesRegex(ValueError, "different inputs"):
                        adaptive.cross_fit(sums, cache=cache, panel_key="a")
                sums[1, 0, 1, 1, 2] += 1
                with self.assertRaisesRegex(ValueError, "different inputs"):
                    adaptive.cross_fit(sums, cache=cache, panel_key="a")
            self.assertEqual(panels.digest(cache), signature)
            cache.write_bytes(b"PK\003\004")
            with self.assertRaises(ValueError):
                adaptive.cross_fit(sums, cache=cache, panel_key="a")

    def test_screen_fit_for_named_review_and_replay(self):
        with TemporaryDirectory() as tmp, redirect_stdout(StringIO()):
            root = Path(tmp)
            p = root/"input"
            fixture(p, family=True)
            common = ["--roster", str(p/"panel.tsv"), "--archive", str(p/"panel.npz"),
                      "--snp", str(p/"markers.snp"), "--moments", str(root/"counts.npz")]
            fit = ["--fit-cache", str(root/"fit.npz")]
            screen = ["screen", *common, "--out", str(root/"screen"), "--all-pairs"]
            review = ["first-degree", *common, "--out", str(root/"review"), "--pair", "S10", "S11"]
            main(screen+fit)
            main(review)
            with patch.object(adaptive, "learn", side_effect=AssertionError("unexpected refit")):
                main(screen+fit+["--replay"])
                main(review+fit+["--replay"])
            for path in (p/"panel.tsv", root/"counts.npz", root/"review"/"fit.npz"):
                with redirect_stderr(StringIO()) as err, self.assertRaises(SystemExit):
                    main(review+["--fit-cache", str(path), "--replay"])
                self.assertIn("separate file", err.getvalue())

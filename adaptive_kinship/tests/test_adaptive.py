"""Small synthetic checks for the adaptive estimator. No ancient genotypes required."""
from contextlib import redirect_stdout
import io
from pathlib import Path
import tempfile
import unittest

import numpy as np

from adaptive_kinship.adaptive import apply_quality, cross_fit, screen_mask, passes, segment_support, run
from adaptive_kinship.consensus import consensus
from adaptive_kinship.hierarchy import Hierarchy, family_weights, neighbor_limit
from adaptive_kinship.panels import Panel, load_panel, moments, primary_rows, write


def sample(nested=True, relatives=False, mixed=False):
    # Four ordinary groups, two sharing each broader background. No site labels.
    group = np.arange(48) // 12
    first = np.where(group >= 2, 1., -1.)
    sub = np.where(group % 2, 1., -1.)
    if mixed:
        first[11], sub[11] = 0., 0.
    distance = np.ones((48, 48))
    if nested:
        distance -= .06 * np.outer(first, first)
        distance -= .025 * np.outer(sub, sub) * (group[:, None]//2 == group//2)
    if relatives:
        distance[0, 1] = distance[1, 0] = .68
    data = np.empty((3, 2, 3, 48, 48))
    for mode, expected in enumerate((30000, 6000)):
        data[:, mode, 0] = 4 * expected
        data[:, mode, 1] = distance * expected
        data[:, mode, 2] = expected
    return data


class Inference(unittest.TestCase):
    def test_recover_two_levels_and_one_pair(self):
        fit = cross_fit(sample(relatives=True))
        self.assertEqual([v["leaves"] for v in fit.quality], [4]*6)
        self.assertEqual(len(fit.consensus), 4)
        m = np.array(list(fit.consensus.values())).T
        np.testing.assert_allclose(m.sum(axis=1), 1.)
        index = m.argmax(axis=1)
        np.testing.assert_array_equal(index[:, None] == index, np.arange(48)[:, None]//12 == np.arange(48)//12)
        self.assertTrue(all(z["adaptive_rmse"] < z["flat_rmse"] for z in fit.quality))
        self.assertTrue(screen_mask(fit)[0, 1])
        self.assertEqual(np.triu(screen_mask(fit), 1).sum(), 1)
        self.assertTrue(all(r["components"] == 47 for r in fit.iterations))

    def test_no_split_and_determinism(self):
        data = sample(False)
        a, b = cross_fit(data), cross_fit(data)
        self.assertEqual(a.members, b.members)
        np.testing.assert_array_equal(a.predictions, b.predictions)
        self.assertEqual(set(a.consensus), {"R"})
        self.assertFalse(screen_mask(a).any())
        self.assertTrue(all(x["adaptive_rmse"] == x["flat_rmse"] for x in a.quality))

    def test_intermediate_weights(self):
        fit = cross_fit(sample(mixed=True))
        for fold in range(3):
            left = sum(r["weight"] for r in fit.members
                       if r["held"] == fold and r["idx"] == 11 and r["path"].startswith("R0"))
            self.assertTrue(.25 < left < .75)

    def test_chromosome_separation(self):
        data = sample()
        a = cross_fit(data)
        data[0, :, 1] = sample(False, relatives=True)[0, :, 1]
        b = cross_fit(data)
        np.testing.assert_array_equal(a.predictions[0], b.predictions[0])
        for field in ("members", "nodes", "iterations"):
            self.assertEqual(*[[r for r in getattr(x, field) if r["held"] == 0] for x in (a, b)])
        self.assertNotEqual(a.ratio[0, 0, 1], b.ratio[0, 0, 1])
        self.assertEqual(b.quality[4]["leaves"], 1)

    def test_validation_rejects_transient_structure(self):
        data = sample()
        data[2] = sample(False)[2]
        fit = cross_fit(data)
        self.assertEqual(fit.quality[0]["leaves"], 1)
        self.assertEqual(fit.quality[4]["leaves"], 4)
        self.assertEqual(set(fit.consensus), {"R"})
        self.assertTrue((fit.reason == 4).any())

    def test_abstentions_and_quality(self):
        data = sample(False, relatives=True)
        data[:, :, :, 5, 7:] = 0
        data[:, :, :, 7:, 5] = 0
        data[:, :, :, 5, 6] = data[:, :, :, 6, 5] = 0
        fit = cross_fit(data)
        self.assertEqual(fit.reason[5, 6], 1)
        self.assertEqual(fit.reason[5, 1], 2)
        self.assertTrue(screen_mask(fit)[0, 1])
        rows = [dict(genetic_id=str(k), master_id=str(k), damage=str(int(k == 0))) for k in range(48)]
        apply_quality(fit, rows)
        self.assertEqual(fit.reason[0, 1], 5)
        self.assertFalse(screen_mask(fit)[0, 1])

    def test_component_weight_and_nearest(self):
        edges = np.zeros((12, 12), bool)
        edges[0, 1] = edges[1, 2] = True
        votes, components = family_weights(edges)
        self.assertEqual(len(set(components)), 10)
        self.assertAlmostEqual(votes[:3].sum(), 1.)
        x = np.random.default_rng(5).random((12, 12))
        w = 1 - np.eye(12)
        correct = np.median(np.sort(np.where(w, x, np.inf), axis=1)[:, 2:8], axis=1)
        np.testing.assert_allclose(neighbor_limit(x, w), np.minimum.outer(correct, correct))

    def test_binary_tree_alignment_and_stopping(self):
        x = np.repeat(np.eye(2), 12, axis=0)
        a = Hierarchy(x, ["R0", "R1"], [])
        b = Hierarchy(x[:, ::-1], ["R0", "R1"], [])
        c = Hierarchy(np.roll(x, 6, axis=0), ["R0", "R1"], [])
        nodes, masses = consensus([a, b, a])
        self.assertEqual(nodes[0]["min_overlap"], 1.)
        np.testing.assert_array_equal(masses["R0"], x[:, 0])
        nodes, masses = consensus([a, b, c])
        self.assertEqual(nodes[0]["decision"], "weak_agreement")
        self.assertEqual(list(masses), ["R"])

    def test_thresholds_and_tract_symmetry(self):
        self.assertTrue(passes([4.43, 2.], [.95]))
        self.assertFalse(passes([8., 1.99], [.8]))
        self.assertFalse(passes([8., 4.], [.95001]))
        h = dict(tract_k1_alt_all=.15, tract_k1_ref_all=.15, ibd_cm_all=80, ibd_cm_tv=25,
                 llr_all=10, llr_tv=3.5, max_tract_all=21, max_tract_tv=15)
        self.assertTrue(segment_support(h))
        h["tract_k1_ref_all"] = .149
        self.assertFalse(segment_support(h))


class Input(unittest.TestCase):
    def test_duplicates_role_and_order(self):
        ids = [str(i) for i in range(13)]
        rows = [dict(genetic_id=i, master_id=i) for i in ids]
        rows[0]["master_id"] = "1"
        with self.assertRaises(ValueError):
            primary_rows(rows, ids)
        rows[0]["role"] = "SELF_CTRL"
        self.assertEqual(primary_rows(rows, ids)[1], list(range(1, 13)))
        with self.assertRaises(ValueError):
            primary_rows(rows, ids[::-1])

    def test_packing_map_and_masks(self):
        with tempfile.TemporaryDirectory() as folder:
            folder = Path(folder)
            roster, archive, snp = (folder / s for s in ("test.tsv", "test.npz", "test.snp"))
            ids = list("abcdefghijkl")
            write(roster, [dict(genetic_id=i, master_id=i) for i in ids])
            snp.write_text("".join(f"s{c} {c} .1 10000 A C\ns{c}b {c} .2 10000000 C T\n"
                                   for c in range(1, 23)))
            packed = np.tile(np.array([0, 170, 85], np.uint8).repeat(4)[:, None], (1, 11))
            np.savez(archive, genetic_id=ids, packed_mat=packed)
            with self.assertWarnsRegex(RuntimeWarning, "lacks snp_sha256"):
                p = load_panel(roster, archive, snp)
            self.assertEqual(p.floor, 8)
            self.assertEqual(p.g.shape, (12, 43))
            self.assertEqual(p.tv.sum(), 22)
            self.assertTrue((p.g[4] == 2).all())
            self.assertTrue((p.g[8] == 1).all())
            np.testing.assert_allclose(p.hs, .5)
            with redirect_stdout(io.StringIO()):
                _, calls = run(p, folder / "out")
            self.assertEqual(calls, [])
            header, = (folder / "out/screen.tsv").read_text().splitlines()
            self.assertEqual(header.split("\t")[-1], "call")
            snp.write_text("".join(reversed(snp.read_text().splitlines(keepends=True))))
            with self.assertRaises(ValueError):
                load_panel(roster, archive, snp)
            np.savez(archive, genetic_id=ids, packed_mat=packed, snp_sha256="wrong")
            with self.assertRaisesRegex(ValueError, "map do not match"):
                load_panel(roster, archive, snp)

    def test_mismatch_and_cache(self):
        g = np.array([[0, 1, 2, 3], [2, 0, 2, 2]], np.uint8)
        p = Panel([{}, {}], g, np.array([1, 1, 2, 3]), np.arange(4.),
                  np.array([True, False, True, True]), np.full(4, .5), np.full(4, .5), 8, [])
        with tempfile.TemporaryDirectory() as temp:
            cache = Path(temp) / "x.npz"
            data = moments(p, cache)
            np.testing.assert_array_equal(data, moments(p, cache))
            np.testing.assert_allclose(data[0, 0, :, 0, 1], [2, 1.5, 1])
            np.testing.assert_allclose(data[0, 1, :, 0, 1], [1, 1., .5])
            np.testing.assert_allclose(data[1, 0, :, 0, 1], [1, 0., .5])
            np.testing.assert_allclose(data[2, 0, :, 0, 1], [0, 0., 0.])


if __name__ == "__main__":
    unittest.main()

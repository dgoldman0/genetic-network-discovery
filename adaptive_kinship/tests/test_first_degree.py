"""Exact tiny pedigrees, native boundaries and public CLI behavior."""
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import math
import unittest

import numpy as np

from adaptive_kinship import adaptive, first_degree as model, panels, regional
from adaptive_kinship.__main__ import main
from synthetic_panel import fixture


class Inheritance(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = TemporaryDirectory()
        cls.addClassCleanup(folder.cleanup)
        cls.fit = model.compile_model(folder.name)

    def test_exact_parental_transmissions(self):
        # Enumerate the two parental match bits. Insert a missing marker
        # between calls, an evaluation at a marker and an empty chromosome.
        cm = np.array([2., 4., 8., 8., 24., 0.])
        b = np.array([.21, 0., .34, 0., .42, 0.])
        for pattern in product((0, 1), repeat=3):
            for error in (0., .02):
                y = np.array([pattern[0], -1, pattern[1], -1, pattern[2], -1])
                ll, post = model.compare(self.fit, [1, 1, 1, 1, 1, 2], cm, b, y, error=error)
                flip = 2*error*(1-error)
                def emission(k, i):
                    p = flip + (1-2*flip)*b[i]*(1-k/4)
                    return p if y[i] else 1-p
                mass = np.zeros((4, 3))
                for path in product(range(4), repeat=4):
                    prob = .25
                    for a, z, d in zip(path, path[1:], (.02, .04, .16)):
                        r = (1-math.exp(-2*d))/2
                        q = 2*r*(1-r)
                        flips = (a^z).bit_count()
                        prob *= q**flips * (1-q)**(2-flips)
                    for j, i in ((0, 0), (2, 2), (3, 4)):
                        prob *= emission(path[j].bit_count(), i)
                    for j, state in enumerate(path):
                        mass[j, state.bit_count()] += prob
                pc = math.prod(emission(1, i) for i in (0, 2, 4))
                np.testing.assert_allclose(np.exp(ll[0]), [pc, mass[0].sum()], rtol=1e-12)
                np.testing.assert_allclose(post[[0, 1, 2, 4]], mass/mass.sum(axis=1)[:, None], rtol=1e-12)
                np.testing.assert_allclose(post[2], post[3], atol=1e-14)
                np.testing.assert_allclose(post[5], [.25, .5, .25], atol=1e-14)
                self.assertFalse(ll[1:].any())

    def test_reset_and_invalid_native_inputs(self):
        ll, post = model.compare(self.fit, [1, 2], [4., 0.], [.4, .4], [0, 1])
        np.testing.assert_allclose(ll[:, 0], ll[:, 1], atol=1e-14)
        np.testing.assert_allclose(post[:, 2], [.25*.8/.7, .25*.2/.3])
        for chrom, cm, b, y in [
                ([0], [1], [.3], [0]), ([23], [1], [.3], [0]), ([1], [1], [.3], [2]),
                ([1], [1], [.2, .3], [1]), ([1], [0], [np.nan], [1]),
                ([1, 1], [2, 1], [.3, .2], [1, 0]), ([2, 1], [1, 2], [.2, .2], [1, 0])]:
            with self.assertRaises(ValueError):
                model.compare(self.fit, chrom, cm, b, y)

    def test_targeted_adjustment_matches_full_panel(self):
        with TemporaryDirectory() as temp, redirect_stdout(StringIO()):
            root = Path(temp)/"panel"
            fixture(root, family=True)
            p = panels.load_panel(root/"panel.tsv", root/"panel.npz", root/"markers.snp")
            sums = panels.moments(p)
            fit = adaptive.cross_fit(sums)
            adaptive.apply_quality(fit, p.rows)
            fn = regional.compiler(temp)
            full, _ = regional.regional_fit(p, sums, fit, fn)
            pairs = [(8, 10), (10, 11)]
            subset, _ = regional.regional_fit(p, sums, fit, fn, pairs=pairs)
            for k, (i, j) in enumerate(pairs):
                index, = np.flatnonzero((full["i"] == i)&(full["j"] == j))
                for field in ("factor", "ratio", "z"):
                    np.testing.assert_allclose(subset[field][:, k], full[field][:, index], rtol=1e-6)


class Review(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.panel = self.root/"panel"
        self.out = self.root/"results"
        self.roh = self.root/"regions.tsv"
        fixture(self.panel, family=True)

    def run_command(self, *args):
        with redirect_stdout(StringIO()):
            main(["first-degree", "--roster", str(self.panel/"panel.tsv"),
                  "--archive", str(self.panel/"panel.npz"), "--snp", str(self.panel/"markers.snp"),
                  "--out", str(self.out), *map(str, args)])

    def rejected(self, pattern, *args):
        with redirect_stderr(StringIO()) as log, self.assertRaises(SystemExit) as stop:
            self.run_command(*args)
        self.assertEqual(stop.exception.code, 2)
        self.assertIn(pattern, log.getvalue())

    def snapshot(self):
        return {p: (panels.digest(p), p.stat().st_mtime_ns) for p in self.root.rglob("*") if p.is_file()}

    def test_family_controls_holds_and_replay(self):
        args = ["--pair", "S10", "S08", "--pair", "S10", "S11", "--pair", "S04", "S05",
                "--pair", "S12", "S30", "--pair", "S12", "S31"]
        before = self.snapshot()
        self.run_command(*args)
        after = self.snapshot()
        self.assertTrue(before.items() <= after.items())
        summary = panels.read(self.out/"summary.tsv")
        self.assertEqual(len(summary), 10)
        for r in summary:
            self.assertEqual(r["roh"], "unassessed")
            if r["status"] == "conditional":
                self.assertEqual(r["favored"], "parent_child" if r["id1"] == "S08" else "siblings")
                self.assertEqual(int(r["draws_pc"])+int(r["draws_sib"]), 20)
                self.assertEqual(r["strength"], "strong")
            else:
                self.assertEqual(r["delta"], "NA")
                self.assertEqual(r["status"], {"S05": "check_identity", "S30": "low_overlap",
                                              "S31": "damage"}[r["id2"]])
        settings = panels.read(self.out/"sensitivity.tsv")
        chrom = panels.read(self.out/"chromosomes.tsv")
        self.assertEqual(len(settings), 100)
        self.assertEqual(len(chrom), 88)
        for r in summary:
            if r["status"] != "conditional":
                continue
            def matches(row):
                return all(r[k] == row[k] for k in ("id1", "id2", "mode"))
            pieces = list(filter(matches, chrom))
            self.assertEqual(len(pieces), 22)
            self.assertAlmostEqual(sum(float(row["delta"]) for row in pieces), float(r["delta"]))
            for row in pieces:
                self.assertAlmostEqual(float(row["omit_delta"])+float(row["delta"]), float(r["delta"]))
            repeated = list(filter(matches, settings))
            self.assertEqual(len(repeated), 25)
            self.assertEqual(repeated[0]["delta"], r["delta"])
            for label, values in (
                    ("loco", [float(s["omit_delta"]) for s in pieces]),
                    ("draw", [float(s["delta"]) for s in repeated if s["setting"] == "priority"]),
                    ("perturbed", [float(s["delta"]) for s in repeated if s["setting"] in
                                   ("low", "high", "error1", "error2")])):
                self.assertEqual(float(r[label+"_min"]), min(values))
                self.assertEqual(float(r[label+"_max"]), max(values))
        for row in panels.read(self.out/"profile.tsv"):
            self.assertEqual(row["roh_bin"], "NA")
            self.assertAlmostEqual(sum(float(row[k]) for k in ("p0", "p1", "p2")), 1.)
        self.run_command(*args, "--replay")
        self.rejected("fresh output", *args)
        self.assertEqual(after, self.snapshot())
        (self.out/"profile.tsv").write_text("modified")
        self.rejected("Replay mismatch in profile.tsv", *args, "--replay")
        self.assertEqual((self.out/"profile.tsv").read_text(), "modified")

    def test_single_allele_filter(self):
        path = self.panel/"panel.npz"
        with np.load(path, allow_pickle=False) as archive:
            data = dict(archive)
        # Sixteen bytes of 01 calls per person, with eight in common.
        data["packed_mat"][8, :16] = 0x55
        data["packed_mat"][10, 8:24] = 0x55
        np.savez(path, **data)
        self.run_command("--pair", "S08", "S10")
        all_sites, tv = panels.read(self.out/"summary.tsv")
        for row, affected in ((all_sites, 96), (tv, 64)):
            self.assertEqual(row["status"], "conditional")
            self.assertEqual(int(row["heterozygous"]), affected)
            self.assertEqual(int(row["usable"]), int(row["overlaps"])-affected)

    def test_union_of_masks_on_both_people(self):
        self.roh.write_text("genetic_id\tchrom\tstart_cm\tend_cm\n"
                            "S08\t1\t0\t32\nS10\t1\t20\t41\n")
        args = ["--pair", "S08", "S10", "--roh", self.roh]
        self.run_command(*args)
        summary = panels.read(self.out/"summary.tsv")
        chrom = panels.read(self.out/"chromosomes.tsv")
        self.assertEqual(len(summary), 4)
        for mode in ("all", "tv"):
            plain, masked = [r for r in summary if r["mode"] == mode]
            self.assertEqual(plain["removed"], "0")
            counts = [int(r["markers"]) for r in chrom if r["mode"] == mode and r["chrom"] == "1"]
            self.assertGreater(counts[0], 0)
            self.assertEqual(counts[1], 0)
            self.assertEqual(int(plain["markers"])-int(masked["markers"]), counts[0])
            self.assertEqual(plain["roh"], "provided")
        grid = panels.read(self.out/"profile.tsv")
        for r in grid:
            if r["chrom"] == "1" and r["analysis"] == "masked":
                self.assertEqual((r["evidence"], r["markers"], r["roh_bin"]), ("prior_only", "0", "1"))
                self.assertEqual([float(r[k]) for k in ("p0", "p1", "p2")], [.25, .5, .25])
        self.roh.write_text(self.roh.read_text()+"S08\t1\t0\t2\n")
        self.rejected("Replay mismatch in inputs.tsv", *args, "--replay")

    def test_mask_can_leave_insufficient_evidence(self):
        self.roh.write_text("genetic_id\tchrom\tstart_cm\tend_cm\n"+
                            "".join(f"S08\t{c}\t0\t42\n" for c in range(1, 23)))
        self.run_command("--pair", "S08", "S10", "--roh", self.roh)
        rows = panels.read(self.out/"summary.tsv")
        self.assertEqual([r["status"] for r in rows if r["analysis"] == "masked"],
                         ["insufficient_markers"]*2)
        self.assertEqual({r["analysis"] for r in panels.read(self.out/"profile.tsv")}, {"original"})

    def test_bad_requests_protect_inputs(self):
        self.rejected("primary genetic IDs", "--pair", "S00", "unknown")
        self.rejected("distinct pair", "--pair", "S00", "S00")
        self.rejected("distinct pair", "--pair", "S00", "S01", "--pair", "S01", "S00")
        args = ["--pair", "S08", "S10", "--roh", self.roh]
        for line in ["S08\t1\t2\t2", "S08\t0\t0\t1", "S08\t2\tnan\t3", "other\t1\t1\t5",
                     "S08\t1\t80\t90"]:
            self.roh.write_text("genetic_id\tchrom\tstart_cm\tend_cm\n"+line+"\n")
            self.rejected("ROH", *args)
        before = self.snapshot()
        self.rejected("separate file", *args, "--moments", self.roh)
        self.assertFalse(self.out.exists())
        self.assertEqual(before, self.snapshot())

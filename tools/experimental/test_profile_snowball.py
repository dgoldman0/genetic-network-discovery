"""Public protocol controls on a small artificial historical panel."""
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1]))

from prescreen_global import file_sha256, write_tsv
from profile_inputs import read, unpack, verify
from profile_scan import main
from profile_snowball import assignments, check_protocol, Cohort, read_protocol, scores
from test_prescreen_global import _pack_dosages

DEFAULT = HERE / "backward-snowball-v1.json"


def table(path, rows):
    write_tsv(path, rows, list(rows[0]))


class BackwardTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = base = Path(tmp.name)
        bundle, ref, queries = base / "bundle", base / "ref", base / "queries"
        for folder in (bundle, ref, queries):
            folder.mkdir()
        markers = bundle / "markers.snp"
        markers.write_text("".join(f"s{i} 1 {i * .0003} {i+1} A {'G' if i % 2 else 'C'}\n"
                                   for i in range(400)))
        self.digest = file_sha256(markers)
        # Each half has 100 grid sites, 10 filtered array sites and 90 extra sites.
        idx = np.arange(400)
        grid = idx[idx % 200 < 100]
        self.arrays = idx[idx % 200 < 110]
        outside = idx % 200 >= 110
        self.write_map(self.arrays)
        x = ((idx // 2) % 2 * 2).astype("u1")
        y = 2 - x
        weak = x.copy()
        weak[grid[grid % 200 >= 60]] = y[grid[grid % 200 >= 60]]  # z = 2 per half
        names = ["origin", "peer1", "peer2", "peer3", "peer4",
                 "weak", "strong", "sparse", "miss", "one_half"]
        matrix = np.stack([x, y, y, y, y, weak, x, weak, weak, weak])
        matrix[1, outside] = 3
        matrix[7, outside] = 3
        matrix[8, outside] = y[outside]
        matrix[9, 340:] = y[340:]  # passes both total scores, fails right half
        np.savez(bundle / "panel.npz", snp_sha256=self.digest, genetic_id=names,
                 packed_mat=_pack_dosages(matrix))
        self.rows = [dict(genetic_id=name, master_id=name, site="A", country="X",
                          assay="capture", coverage="high", period="recent" if i < 5 else "old",
                          period_order=int(i < 5), mean_ce=150 if i < 5 else -50,
                          early_ce=100 if i < 5 else -100, late_ce=200 if i < 5 else 0)
                     for i, name in enumerate(names)]
        table(bundle / "panel.tsv", self.rows)
        np.savez(ref / "grid.npz", snp_sha256=self.digest, ids=["partner"], g=x[None, grid],
                 loc=grid, p=np.full(len(grid), .5))
        table(ref / "windows.tsv", [dict(window="w", chrom=1, start_bp=1, end_bp=400,
                                          start_cm=0, end_cm=12, left=0, mid=200, right=400)])
        profiles = ["one", "two"]
        np.savez(queries / "calls.npz", snp_sha256=self.digest, profile=profiles, calls=[x, x])
        table(queries / "profiles.tsv", [dict(profile=k, person=k, kind="observed") for k in profiles])
        table(queries / "starts.tsv", [dict(profile=k, seed="same", grid="grid", partner="partner", window="w")
                                       for k in profiles])
        self.prep = base / "prepared"
        self.prepare()

    def write_map(self, sites):
        extra = {} if sites is None else dict(array_sites=sites)
        np.savez(self.root / "ref/map.npz", q=np.full(400, .5), snp_sha256=self.digest, **extra)

    def command(self, action, out, *args):
        argv = [action, "--out", self.root / out, *args]
        if action != "prepare":
            argv += ["--prepared", self.prep]
        self.assertEqual(main(list(map(str, argv))), 0)
        return self.root / out

    def prepare(self):
        self.command("prepare", self.prep, "--bundle", self.root / "bundle",
                     "--reference", self.root / "ref", "--build", "test")

    def scan(self, out="scan", **changes):
        p = dict(read_protocol(DEFAULT), **changes)
        path = self.root / "protocol.json"
        path.write_text(json.dumps(p))
        return self.command("scan", out, "--queries", self.root / "queries", "--protocol", path)

    def extend(self, scan, out="extend", rows=None):
        opts = []
        if rows:
            path = self.root / "strata.tsv"
            table(path, rows)
            opts = ["--strata", path]
        return self.command("extend", out, "--scan", scan, *opts)

    def exchange(self, folder, out="test", *opts):
        return self.command("exchange", out, "--extension", folder, *opts)

    def test_extension_identity_and_gates(self):
        ordinary = self.command("scan", "ordinary", "--queries", self.root / "queries")
        with self.assertRaisesRegex(ValueError, "protocol"):
            self.extend(ordinary)
        scan = self.scan()
        for item in ("entries.tsv", "starts.tsv", "summary.tsv", "assignments.tsv"):
            self.assertEqual((ordinary / item).read_bytes(), (scan / item).read_bytes())
        (self.root / "queries/calls.npz").unlink()
        ext = self.extend(scan, rows=self.rows[::-1])
        summary, = read(ext / "summary.tsv", "tested")
        self.assertEqual(summary, dict(tested="10", enough="8", scores="6", halves="4", paths="4",
                                       new_paths="2", new_targets="2", candidates="2"))
        paths = read(ext / "opportunities.tsv", "target result")
        by_id = {r["target"]: r for r in paths}
        self.assertEqual({k: r["result"] for k, r in by_id.items()},
                         dict(weak="passed", strong="passed", sparse="sparse",
                              miss="scores_failed", one_half="halves_failed"))
        self.assertEqual(by_id["strong"]["already"], "1")
        self.assertEqual(by_id["weak"]["already"], "0")
        self.assertEqual(by_id["weak"]["n"], "180")
        self.assertEqual(by_id["weak"]["tv"], "90")
        self.assertEqual(by_id["sparse"]["z"], "NA")
        self.assertEqual(by_id["one_half"]["gain"], "NA")
        self.assertTrue(all(r["tail"] == "NA" and r["usable"] == "4"
                            for r in read(ext / "extensions.tsv", "tail")))
        candidates = read(ext / "candidates.tsv", "starts")
        self.assertEqual(len(candidates), 2)
        self.assertEqual(json.loads(candidates[1]["starts"]), [["one", "same", 0], ["two", "same", 0]])

    def test_two_intermediates_and_pre_balance_flag(self):
        path = self.root / "bundle/panel.npz"
        with np.load(path) as z:
            calls = unpack(z["packed_mat"], np.arange(400))
            ids = z["genetic_id"]
        calls[4] = calls[0]
        # The strong target still scores 4 on each half, but one allele
        # contributes negatively. It cannot act as an intermediate.
        calls[6, (np.arange(400) % 200 < 60) & (calls[0] == 2)] = 0
        np.savez(path, snp_sha256=self.digest, genetic_id=ids, packed_mat=_pack_dosages(calls))
        self.prep = self.root / "second"
        self.prepare()
        scan = self.scan()
        self.assertEqual({r["person"] for r in read(scan / "entries.tsv", "person")}, {"origin", "peer4"})
        ext = self.extend(scan)
        summary, = read(ext / "summary.tsv", "paths")
        self.assertEqual([summary[k] for k in ("paths", "new_paths", "new_targets", "candidates")],
                         ["8", "4", "2", "4"])
        strong = [r for r in read(ext / "extensions.tsv", "target") if r["target"] == "strong"]
        self.assertEqual([r["already"] for r in strong], ["1"] * 4)

    def test_no_off_array_sites(self):
        self.write_map(np.arange(400))
        self.prep = self.root / "all"
        self.prepare()
        ext = self.extend(self.scan())
        rows = read(ext / "opportunities.tsv", "n result")
        self.assertEqual([(r["n"], r["result"]) for r in rows], [("0", "sparse")] * 10)
        self.assertEqual(read(self.exchange(ext) / "summary.tsv", "p_upper")[0]["p_upper"], "NA")

    def test_observed_and_permuted_denominators(self):
        ext = self.extend(self.scan())
        score = self.exchange(ext)
        full = self.exchange(ext, "full", "--test", "full")
        repeat = self.exchange(ext, "repeat", "--seed", 1347, "--draws", 39)
        self.assertEqual((score / "exchange.tsv").read_bytes(), (repeat / "exchange.tsv").read_bytes())
        for path, passed in [(score, "4"), (full, "2")]:
            rows = [r for r in read(path / "exchange.tsv", "group") if r["group"] == "all"]
            self.assertEqual(len(rows), 40)
            self.assertEqual((rows[0]["enough"], rows[0]["passed"]), ("6", passed))
            # Both profiles must use the same draw. The missing peer changes the denominator.
            self.assertEqual({r["enough"] for r in rows}, {"6", "0"})
            self.assertTrue(all(int(r["passed"]) % 2 == 0 for r in rows))
            self.assertEqual(read(path / "summary.tsv", "p_upper")[0]["p_upper"], "NA")
        meta = verify(full, "exchange")
        self.assertEqual(meta["eligible"], 8)  # includes the sparse opportunities
        self.assertEqual(meta["protocol_sha256"], verify(ext, "extension")["protocol_sha256"])

    def test_strata_and_chronology(self):
        for mode in ("band", "mean", "strict"):
            rows = [r.copy() for r in self.rows]
            rows[5].update(period="recent", period_order=1, mean_ce=120, early_ce=90, late_ce=140)
            ext = self.extend(self.scan("s" + mode, chronology=mode), "e" + mode, rows)
            found = read(ext / "extensions.tsv", "target")
            self.assertEqual(any(r["target"] == "weak" for r in found), mode == "mean")
            if mode == "mean":
                # Only intermediate records strictly later than the target can be ranked.
                self.assertEqual(next(r["peers"] for r in found if r["target"] == "weak"), "5")
                out = self.exchange(ext)
                self.assertEqual(verify(out, "exchange")["incompatible"], 2)

    def test_exchange_strata(self):
        for k in ("period", "coverage", "site", "assay", "country"):
            rows = [r.copy() for r in self.rows]
            rows[1][k] = "different"
            if k == "period":
                rows[1]["period_order"] = 2
            if k == "assay":
                table(self.root / "bundle/panel.tsv", rows)
                self.prep = self.root / "different"
                self.prepare()
            ext = self.extend(self.scan("s" + k), "e" + k, rows)
            out = self.exchange(ext, "x" + k)
            self.assertEqual(verify(out, "exchange")["small_block"], 8)
            self.assertEqual(read(out / "summary.tsv", "observed")[0]["observed"], "NA")
            if k == "assay":
                self.prep = self.root / "prepared"
        cohort = Cohort(self.prep, self.prep / "panel.tsv", read_protocol(DEFAULT))
        mapping, _ = assignments(cohort, 39, 1347)
        for column in mapping.T:
            self.assertEqual(sorted(column[:5]), list(range(5)))
            self.assertEqual(sorted(column[5:]), list(range(5, 10)))

    def test_alternate_protocol_and_no_new_hits(self):
        ext = self.extend(self.scan(weak_z=2.5, min_tv_gain=1000))
        self.assertEqual([r["result"] for r in read(ext / "opportunities.tsv", "result")],
                         ["tract_failed"] * 2)
        self.assertEqual(read(ext / "extensions.tsv", "origin"), [])
        self.assertEqual(verify(self.exchange(ext), "exchange")["eligible"], 0)
        for changes in (dict(weak_z=3), dict(min_z=float("nan")), dict(min_calls=True),
                        dict(min_tv=101), dict(protocol="other"), dict(unknown=1)):
            with self.assertRaises(ValueError):
                check_protocol(dict(read_protocol(DEFAULT), **changes))

    def test_binding_and_alignment(self):
        scan = self.scan()
        with self.assertRaisesRegex(ValueError, "roster"):
            self.extend(scan, rows=self.rows[:-1])
        with self.assertRaisesRegex(ValueError, "Different assay"):
            self.extend(scan, rows=[dict(r, assay="other") for r in self.rows])
        ext = self.extend(scan)
        (ext / "opportunities.tsv").write_text("changed")
        with self.assertRaisesRegex(ValueError, "Changed extension"):
            self.exchange(ext)
        self.assertFalse((self.root / "test").exists())
        (scan / "targets.tsv").write_text("changed")
        with self.assertRaisesRegex(ValueError, "Changed scan"):
            self.extend(scan, "bad")
        self.assertFalse((self.root / "bad").exists())

    def test_require_unfiltered_array_union(self):
        self.prep = self.root / "bad"
        for invalid in (self.arrays[1:], self.arrays[::-1], np.r_[self.arrays, 400]):
            self.write_map(invalid)
            with self.assertRaisesRegex(ValueError, "array_sites"):
                self.prepare()
        self.write_map(None)
        self.prepare()
        with self.assertRaisesRegex(ValueError, "array_sites"):
            self.scan()

    def test_missing_and_polarity(self):
        a, b = np.array([0, 2, 1, 3]), np.array([1, 2, 0, 2])
        q, tv = np.array([.3, .1, .5, .25]), np.array([True, True, False, True])
        result = scores(a, b, q, tv)
        np.testing.assert_allclose(result, scores(2-a[:3], 2-b[:3], 1-q[:3], tv[:3]))
        self.assertEqual(result[:2], (3, 2))


if __name__ == "__main__":
    unittest.main()

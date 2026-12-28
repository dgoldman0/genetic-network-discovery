"""End-to-end screens on synthetic genotype, route and peer controls."""
import json
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1]))

from genetic_network.model import Panel
import prescreen_global as pg
import profile_scan as cli
from tools import stage2_validate
from profile_inputs import read, unpack, verify
from profile_validation import marker_projection
from test_prescreen_global import _pack_dosages
from test_stage2_validate import _write_ibd_bundle


def table(path, rows):
    pg.write_tsv(path, rows, list(rows[0]))


class ProfileTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = root = Path(tmp.name)
        self.bundle = b = _write_ibd_bundle(root / "bundle")
        self.ref = root / "ref"
        self.ref.mkdir()
        self.prep = root / "prepared"
        self.panel = root / "panel.jsonl"
        snp = b / "markers.snp"
        lines = snp.read_text().splitlines()
        for i in range(3600):
            fields = lines[i].split()
            fields[2] = f"{i * .00005:.8f}"
            lines[i] = "\t".join(fields)
        snp.write_text("\n".join(lines) + "\n")
        self.sha = pg.file_sha256(snp)
        self.m = m = len(lines)
        with np.load(b / "panel.npz") as z:
            self.ids = z["genetic_id"].tolist()
            g = unpack(z["packed_mat"], np.arange(m))
        self.x = x = np.random.default_rng(64).integers(0, 2, m, dtype="u1") * 2
        g[self.ids.index("REL_A")] = x
        np.savez(b / "panel.npz", packed_mat=_pack_dosages(g), genetic_id=self.ids, snp_sha256=self.sha)
        np.savez(self.ref / "map.npz", q=np.full(m, .5), snp_sha256=self.sha)
        np.savez(self.ref / "grid.npz", g=x[None, :2400], p=np.full(2400, .5), loc=np.arange(2400),
                 ids=["partner"], snp_sha256=self.sha)
        table(self.ref / "windows.tsv", [dict(window="w", chrom=1, start_bp=100000, end_bp=96060000,
                                             start_cm=0, end_cm=12, left=0, mid=1200, right=2400)])
        table(self.ref / "centromeres.tsv", [dict(chrom=c, cent_start=0, cent_end=0) for c in range(1, 23)])
        self.prepare()
        self.records = [dict(kind="panel", name="test", schema=1, build="test", min_cm=4)]
        self.records.extend(dict(kind="person", id=g, date="100-110 CE", mean_ce="105",
                                 assay="test", review="none", root=True, reserved=False) for g in self.ids)
        self.records.append(dict(kind="link", a="REL_A", b="REL_B", ref="first",
                                 span=[1, 100000, 88100000, 1, 2], map_id="source"))
        self.graph()
        self.q = root / "group"
        self.queries(self.q, True)

    def run_cli(self, *argv):
        self.assertEqual(cli.main([str(x) for x in argv]), 0)

    def prepare(self):
        self.run_cli("prepare", "--reference", self.ref, "--bundle", self.bundle, "--build", "test",
                     "--out", self.prep)

    def graph(self):
        self.panel.write_text("".join(json.dumps(r) + "\n" for r in self.records))

    def queries(self, path, group):
        path.mkdir()
        rows = [dict(profile="d", person="one", kind="observed", opposite="", template="")]
        data = [self.x]
        if group:
            rows += [dict(profile="a", person="two", kind="phased", opposite="b", template="d"),
                     dict(profile="b", person="three", kind="phased", opposite="a", template="d"),
                     dict(profile="c", person="two", kind="inferred", opposite="b", template=""),
                     dict(profile="none", person="four", kind="imputed", opposite="", template="")]
            data += [self.x, 2 - self.x, self.x, np.full(self.m, 3, dtype="u1")]
        table(path / "profiles.tsv", rows)
        np.savez(path / "calls.npz", calls=data, profile=[r["profile"] for r in rows], snp_sha256=self.sha)

    def scan(self, path, out, *args):
        self.run_cli("scan", "--prepared", self.prep, "--queries", path, "--out", out, *args)

    def test_single_group_and_graph_only(self):
        single = self.root / "single"
        self.queries(single, False)
        one, group = self.root / "one", self.root / "all"
        self.scan(single, one)
        self.scan(self.q, group, "--panel", self.panel)
        hits = read(group / "entries.tsv", "profile mode")
        self.assertEqual(read(one / "entries.tsv", "mode"), [r for r in hits if r["profile"] == "d"])
        modes = {(r["profile"], r["mode"]) for r in hits if r["person"] == "REL_A"}
        self.assertEqual(modes, {("d", "diploid"), ("a", "template"), ("a", "direct"), ("c", "direct")})
        selected = self.root / "selected"
        self.scan(self.q, selected, "--profile", "a")
        self.assertEqual(read(selected / "entries.tsv", "mode"), [r for r in hits if r["profile"] == "a"])
        self.assertEqual(read(group / "assignments.tsv", "assignment")[0]["assignment"], "a")
        self.assertEqual(read(group / "summary.tsv", "kept")[-1]["kept"], "0")
        self.assertTrue(any(r["same_subject"] == "1" for r in read(group / "routes/shared.tsv", "same_subject")))
        paths = read(group / "routes/paths.tsv", "rule target")
        self.assertEqual({r["rule"] for r in paths}, {"calendar", "mean"})
        self.assertTrue(all(r["target"] == "REL_B" for r in paths))
        self.records.append(dict(kind="link", a="REL_B", b="UNREL_A", ref="second",
                                 span=[1, 16100000, 80100000, 30, 40], map_id="another"))
        self.graph()
        before = self.panel.read_bytes()
        out = self.root / "again"
        (self.prep / "packed.npy").unlink()
        (self.q / "calls.npz").unlink()
        self.run_cli("routes", "--prepared", self.prep, "--scan", group, "--panel", self.panel, "--out", out)
        longer = [r for r in read(out / "paths.tsv", "path") if r["target"] == "UNREL_A"]
        self.assertTrue(longer)
        self.assertEqual(longer[0]["path"], "REL_A>REL_B>UNREL_A")
        self.assertEqual([float(longer[0][k]) for k in ("start_cm", "end_cm")], [2, 10])
        self.assertEqual(self.panel.read_bytes(), before)

    def test_reject_changed_maps_and_inputs(self):
        out = self.root / "out"
        with self.assertRaisesRegex(ValueError, "fresh"):
            self.prepare()
        np.savez(self.q / "calls.npz", snp_sha256="other")
        with self.assertRaisesRegex(ValueError, "marker"):
            self.scan(self.q, out)
        self.assertFalse(out.exists())
        (self.prep / "panel.tsv").write_text("changed")
        with self.assertRaisesRegex(ValueError, "Changed reference"):
            self.scan(self.q, out)

    def test_hold_and_binding(self):
        evidence = self.root / "pedigrees.jsonl"
        arm = dict(kind="arm", release=Panel.read(self.panel).digest, a="REL_A", b="REL_B", evidence="hold",
                   parent="unknown", copy="unknown", markers=None, detection=None, source="test")
        evidence.write_text(json.dumps(arm))
        out = self.root / "out"
        self.scan(self.q, out, "--panel", self.panel, "--evidence", evidence)
        self.assertEqual(read(out / "routes/paths.tsv", "path"), [])
        self.records[0]["name"] = "another release"
        self.graph()
        with self.assertRaisesRegex(ValueError, "Different evidence"):
            self.run_cli("routes", "--prepared", self.prep, "--scan", out, "--panel", self.panel,
                         "--evidence", evidence, "--out", self.root / "again")
        (out / "entries.tsv").write_text("")
        with self.assertRaisesRegex(ValueError, "Changed scan"):
            self.run_cli("routes", "--prepared", self.prep, "--scan", out, "--panel", self.panel,
                         "--out", self.root / "again")


    def test_single_shared_fit_and_reuse(self):
        scan = self.root / "scan"
        self.scan(self.q, scan)
        pairs = self.root / "pairs.tsv"
        pairs.write_text("a\tb\nd\tREL_A\nREL_B\ta\n")
        options = ["validate", "--prepared", self.prep, "--queries", self.q, "--scan", scan,
                   "--pairs-tsv", pairs, "--peer-min-snps", 10, "--entry-windows"]
        cold, warm = self.root / "cold", self.root / "warm"
        with patch.object(stage2_validate, "fit_oof_svd", wraps=pg.fit_oof_svd) as fit:
            self.run_cli(*options, "--workers", 2, "--out", cold)
            self.run_cli(*options, "--reuse", cold, "--out", warm)
            self.assertEqual(fit.call_count, 1)
        for k in ("validation_summary", "peers", "substitutions", "tracts"):
            name = "stage2/" + k + ".tsv"
            self.assertEqual((cold / name).read_bytes(), (warm / name).read_bytes())
        rows = read(cold / "stage2/peers.tsv", "peer_id")
        self.assertTrue(rows)
        self.assertFalse({"a", "b", "c", "d", "none"} & {r["peer_id"] for r in rows})
        manual = [r for r in read(cold / "stage2/tracts.tsv", "source") if r["source"] == "manual_window"]
        self.assertEqual(len(manual), 1)
        self.assertEqual({manual[0]["a"], manual[0]["b"]}, {"d", "REL_A"})
        with self.assertRaisesRegex(ValueError, "Different population"):
            self.run_cli(*options, "--profile", "a", "--profile", "d", "--reuse", cold,
                         "--out", self.root / "bad")
        with (self.q / "profiles.tsv").open("a") as stream:
            stream.write("\n")
        with self.assertRaisesRegex(ValueError, "Different query"):
            self.run_cli(*options, "--out", self.root / "bad")

    @unittest.skipUnless(any(os.environ.get("PRESCREEN_TEST_" + k) == "1" for k in ("CUDA", "ROCM")),
                         "set PRESCREEN_TEST_CUDA or PRESCREEN_TEST_ROCM on GPU hardware")
    def test_device_stage2_matches_numpy(self):
        scan = self.root / "scan"
        self.scan(self.q, scan)
        args = ["validate", "--prepared", self.prep, "--queries", self.q, "--scan", scan,
                "--profile", "d", "--peer-min-snps", 10, "--entry-windows"]
        cpu = self.root / "numpy"
        self.run_cli(*args, "--out", cpu)
        for backend in ("cuda", "rocm"):
            if os.environ.get("PRESCREEN_TEST_" + backend.upper()) != "1":
                continue
            out = self.root / backend
            self.run_cli(*args, "--count-backend", backend, "--gpu-memory-mib", 1, "--out", out)
            for k in ("validation_summary", "peers", "substitutions", "tracts"):
                name = "stage2/" + k + ".tsv"
                self.assertEqual((cpu / name).read_bytes(), (out / name).read_bytes())
            with np.load(out / "embedding.npz") as x, np.load(cpu / "embedding.npz") as y:
                for k in ("embedding", "r_all"):
                    np.testing.assert_array_equal(x[k], y[k])

    def test_global_fit_no_second_calibration(self):
        scan = self.root / "scan"
        self.scan(self.q, scan)
        pairs = self.root / "pairs.tsv"
        pairs.write_text("a\tb\na\tREL_B\n")
        args = ["validate", "--prepared", self.prep, "--queries", self.q, "--scan", scan,
                "--profile", "a", "--peer-min-snps", 10, "--pairs-tsv", pairs, "--global-screen"]
        out = self.root / "global-check"
        with patch.object(pg, "fit_oof_svd", wraps=pg.fit_oof_svd) as fit, \
                patch.object(pg, "load_packed_bundle", wraps=pg.load_packed_bundle) as loader, \
                patch.object(stage2_validate, "fit_oof_svd", side_effect=AssertionError):
            self.run_cli(*args, "--out", out)
            self.assertEqual(loader.call_count, 1)
            self.run_cli(*args, "--reuse", out, "--out", self.root / "repeat")
            self.assertEqual(fit.call_count, 1)
        self.assertEqual(verify(out, "validation")["profiles"], ["a"])

    def test_frozen_partner_and_zero_matches(self):
        out = self.root / "frozen"
        table(self.q / "starts.tsv", [dict(profile="d", seed="fixed", grid="grid", partner="partner", window="w")])
        self.scan(self.q, out)
        self.assertEqual(read(out / "starts.tsv", "seed")[0]["seed"], "fixed")
        self.run_cli("validate", "--prepared", self.prep, "--queries", self.q, "--scan", out,
                     "--profile", "none", "--out", self.root / "empty")
        self.assertEqual(verify(self.root / "empty", "validation")["pairs"], 0)

    def test_leave_family_out_and_collection(self):
        roster = self.bundle / "panel.tsv"
        rows = read(roster, "genetic_id")
        for r in rows:
            local = r["genetic_id"] in {"REL_A", "REL_B"}
            r.update(local_family=r["genetic_id"] if local else "", local_representative=int(local))
        table(roster, rows)
        self.prep = self.root / "regional"
        self.prepare()
        context = self.root / "context/merged"
        context.mkdir(parents=True)
        (context / "pedigrees.jsonl").write_text("")
        self.panel.rename(self.root / "merged.jsonl")
        out = self.root / "check"
        self.scan(self.q, out, "--collection", self.root)
        # One representative left cannot meet the local reference coverage floor.
        hits = [r for r in read(out / "entries.tsv", "profile") if r["person"] == "REL_A"]
        self.assertEqual([(r["mode"], r["kept"]) for r in hits], [("diploid", "0")])
        self.assertEqual(read(out / "routes/paths.tsv", "path"), [])

    def test_bad_comparison_copy_and_marker_order(self):
        rows = read(self.q / "profiles.tsv", "profile")
        rows[1]["opposite"] = "a"
        table(self.q / "profiles.tsv", rows)
        with self.assertRaisesRegex(ValueError, "different comparison"):
            self.scan(self.q, self.root / "bad")
        self.prep = self.root / "reordered"
        roster = self.bundle / "panel.tsv"
        table(roster, list(reversed(read(roster, "genetic_id"))))
        with self.assertRaisesRegex(ValueError, "roster order"):
            self.prepare()

    def test_marker_projection_requires_matching_polarity(self):
        a, b = self.root / "a.snp", self.root / "b.snp"
        a.write_text("s 1 0 100 A G\nt 2 0 200 G T\n")
        b.write_text("x 1 0 50 T C\ns 1 0 100 A G\nt 2 0 200 G T\n")
        pos, m = marker_projection(a, b)
        self.assertEqual((pos.tolist(), m), ([1, 2], 3))
        b.write_text("s 1 0 100 G A\nt 2 0 200 G T\n")
        with self.assertRaisesRegex(ValueError, "alleles"):
            marker_projection(a, b)


if __name__ == "__main__":
    unittest.main()

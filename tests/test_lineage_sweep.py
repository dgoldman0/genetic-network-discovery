"""Tests for read-only bulk lineage sweeps and exact parity with report()."""
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from genetic_network.lineages import read, report, sweep
from genetic_network.lineages.evidence import Evidence
from genetic_network.lineages.projection import projection_header
from genetic_network.model import Panel, encode
from tests.test_lineages import call, fixture, header, table, tree


ROOT = Path(__file__).resolve().parents[1]


def oracle_pairs(panel, calls, **kwargs):
    """Reference set of unordered (a, b, system) compatible/label_only matches via report()."""
    evidence = Evidence(panel, calls, kwargs.get("sources"))
    systems = (kwargs["system"],) if kwargs.get("system") else ("Y", "mt")
    found = {}
    for person in sorted(evidence.people):
        if not any((person, s) in evidence.calls for s in systems):
            continue
        res = report(panel, calls, start=person, **kwargs)
        by_target_sys = {}
        for row in table(res, "comparisons"):
            if row["finding"] in ("compatible", "label_only"):
                a, b = sorted((row["a"], row["b"]))
                by_target_sys.setdefault((a, b, row["system"]), []).append(row)
        for key, rows in by_target_sys.items():
            rel = "exact" if any(r["state"] in ("same_branch", "same_label") for r in rows) else "nested"
            finding = rows[0]["finding"]
            found[key] = (rel, finding)
    return found


class LineageSweepTests(unittest.TestCase):
    def test_exact_parity_with_report_oracle_mixed_features(self):
        rows = fixture()
        # Add an extra dated historical person F and participant Q
        rows.insert(6, dict(kind="person", id="F", mean_ce=980, date="950-1010 CE",
                            assay="a", review="none", root=False, reserved=False))
        rows.insert(7, dict(kind="person", id="G", mean_ce=1020, date="1000-1040 CE",
                            assay="a", review="none", root=False, reserved=False))
        panel = Panel(rows)
        # Mix: native tree with alias, untreed same-label match, blank archive + BAM markers,
        # conflicting replicate (review), female Y (review), hold, and dual Y + mt match.
        calls = [
            header(panel),
            tree("Y", tree="synthetic", version="1", aliases={"OldG": "G"}),
            tree("mt", tree="mtree", version="1", aliases={}),
            call("A", "G1", system="Y", tree="synthetic", version="1", support="supported"),
            call("B", "OldG", system="Y", tree="synthetic", version="1", support="reported"),
            call("C", "G1", system="Y", tree="synthetic", version="1", support="supported"),
            # D has blank archive + BAM markers G1 (benign blank coexistence)
            call("D", None, system="Y", tree=None, version=None, method="archive", support="uncertain", id="Dy_blank"),
            call("D", "G1", system="Y", tree="synthetic", version="1", method="markers", support="supported", id="Dy_bam"),
            # E has untreed literal "G1" matching A/C/D via same_label fallback!
            call("E", "G1", system="Y", tree=None, version=None, support="reported"),
            # F has conflicting Y replicates -> enters review, must match nobody on Y
            call("F", "G1", system="Y", tree="synthetic", version="1", support="supported", id="Fy1"),
            call("F", "K", system="Y", tree="synthetic", version="1", support="supported", id="Fy2"),
            # G is female with Y call -> enters review on Y, still matches on mt!
            call("G", "G1", system="Y", tree="synthetic", version="1", support="supported"),
            # mtDNA calls creating dual Y + mt matches for (A, C) exact and (A, B) nested
            call("A", "G1", system="mt", tree="mtree", version="1", support="supported"),
            call("B", "G", system="mt", tree="mtree", version="1", support="reported"),
            call("C", "G1", system="mt", tree="mtree", version="1", support="supported"),
            call("G", "G1", system="mt", tree="mtree", version="1", support="supported"),
            dict(kind="hold", a="C", b="D", source="identity_hold"),
        ]
        evidence_records = [
            dict(kind="birth", release=panel.digest, source="s", person="A", early=950, late=1000, sex="M"),
            dict(kind="birth", release=panel.digest, source="s", person="B", early=960, late=1010, sex="M"),
            dict(kind="birth", release=panel.digest, source="s", person="C", early=1150, late=1200, sex="M"),
            dict(kind="birth", release=panel.digest, source="s", person="D", early=980, late=1020, sex="M"),
            dict(kind="birth", release=panel.digest, source="s", person="E", early=990, late=1030, sex="M"),
            dict(kind="birth", release=panel.digest, source="s", person="F", early=950, late=1010, sex="M"),
            dict(kind="birth", release=panel.digest, source="s", person="G", early=1000, late=1040, sex="F"),
        ]

        for labels_only in (False, True):
            expected = oracle_pairs(panel, calls, labels_only=labels_only,
                                    records=evidence_records, hide=[("A", "D")])
            res = sweep(panel, calls, labels_only=labels_only,
                        records=evidence_records, hide=[("A", "D")])
            actual = {
                (r["a"], r["b"], r["system"]): (r["relation"], r["finding"])
                for r in table(res, "matches")
            }
            self.assertEqual(actual, expected)
            # Confirm F and G are flagged in review_people on Y, never appearing in Y matches
            self.assertEqual(table(res, "summary")[0]["review_people"], 2)
            self.assertFalse(any(r["system"] == "Y" and ("F" in (r["a"], r["b"]) or "G" in (r["a"], r["b"]))
                                 for r in table(res, "matches")))
            # Confirm hold (C, D) and hidden (A, D) are excluded
            self.assertNotIn(("C", "D", "Y"), actual)
            self.assertNotIn(("A", "D", "Y"), actual)

        # Check exact_only and max_gap filters
        res_exact = sweep(panel, calls, records=evidence_records, exact_only=True)
        self.assertTrue(all(r["relation"] == "exact" for r in table(res_exact, "matches")))
        self.assertNotIn(("A", "B", "Y"), {(r["a"], r["b"], r["system"]) for r in table(res_exact, "matches")})
        self.assertIn(("A", "C", "Y"), {(r["a"], r["b"], r["system"]) for r in table(res_exact, "matches")})

        # Gap between A (950-1000) and C (1150-1200) is 150 yr; max_gap=100 drops (A, C), keeps (A, B)
        res_gap100 = sweep(panel, calls, records=evidence_records, max_gap=100)
        pairs_100 = {(r["a"], r["b"], r["system"]) for r in table(res_gap100, "matches")}
        self.assertNotIn(("A", "C", "Y"), pairs_100)
        self.assertIn(("A", "B", "Y"), pairs_100)
        self.assertIn(("A", "E", "Y"), pairs_100)  # untreed fallback caught!

        # Dual Y + mt table captures (A, C) exact_both=1, plus (A, B) and (B, C) nested (exact_both=0)
        res_full = sweep(panel, calls, records=evidence_records)
        dual = {(r["a"], r["b"]): r for r in table(res_full, "dual")}
        self.assertEqual(dual["A", "C"]["exact_both"], 1)
        self.assertEqual(dual["A", "B"]["exact_both"], 0)
        self.assertEqual(dual["B", "C"]["exact_both"], 0)
        self.assertEqual(table(res_full, "summary")[0]["dual_exact_matches"], 1)
        self.assertEqual(table(res_full, "summary")[0]["dual_matches"], 3)

        # Non-union panel rejects cross_panel=True
        with self.assertRaises(ValueError):
            sweep(panel, calls, cross_panel=True)

    def test_projection_and_multi_origin_parity(self):
        panel = Panel(fixture())
        calls = [
            header(panel),
            call("D", "G", system="mt", tree=None, version=None, method="archive", support="reported"),
            call("E", "G1", system="mt", tree="PhyloTree", version="17.3", method="markers",
                 support="supported", id="Emt_bam"),
            call("A", "K", system="mt", tree="PhyloTree", version="17.3", method="markers",
                 support="supported", id="Amt_bam"),
            call("B", "G1", system="mt", tree="PhyloTree", version="17.3", method="markers",
                 support="reported", id="Bmt_bam"),
        ]
        base = Evidence(panel, calls)
        proj = [
            projection_header(panel, base),
            tree("mt", tree="PhyloTree RSRS", version="17.2", aliases={}),
            dict(
                kind="project", system="mt", tree="PhyloTree RSRS", version="17.2",
                origins=[
                    dict(method="archive", support="reported", tree=None, version=None),
                    dict(method="markers", support="supported", tree="PhyloTree", version="17.3"),
                    dict(method="markers", support="reported", tree="PhyloTree", version="17.3"),
                ],
                observations={k: r["branch"] for k, r in base.observations.items()},
            ),
        ]
        expected = oracle_pairs(panel, calls, system="mt", projection=proj)
        res = sweep(panel, calls, system="mt", projection=proj)
        actual = {
            (r["a"], r["b"], r["system"]): (r["relation"], r["finding"])
            for r in table(res, "matches")
        }
        self.assertEqual(actual, expected)
        # Confirm methods provenance distinguishes archive+markers pairs
        rows = {(r["a"], r["b"]): r for r in table(res, "matches")}
        self.assertEqual(rows["D", "E"]["methods"], '["archive","markers"]')
        self.assertEqual(rows["B", "E"]["methods"], '["markers"]')
        self.assertIn("projection_sha256", table(res, "summary")[0])

    def test_crosswalk_projection_sweep_parity_poseidon_vs_aadr(self):
        panel = Panel(fixture())
        calls = [
            header(panel),
            call("D", "I1-G1", system="Y", tree=None, version=None, method="archive", support="reported", id="D_pos"),
            call("E", "G1", system="Y", tree=None, version=None, method="archive", support="reported", id="E_aadr"),
            call("A", "R1a1a~", system="Y", tree=None, version=None, method="archive", support="reported", id="A_pos"),
            call("B", "I1-G1", system="Y", tree=None, version=None, method="archive", support="reported", id="B_pos"),
            call("B", "G1", system="Y", tree="YFull", version="12.03-bam", method="markers", support="supported", id="B_bam"),
        ]
        base = Evidence(panel, calls)
        by_id = {r["id"]: k for k, r in base.observations.items()}
        proj = [
            projection_header(panel, base),
            tree("Y", tree="YFull", version="12.03", aliases={}),
            dict(
                kind="project", system="Y", tree="YFull", version="12.03",
                origins=[
                    dict(method="archive", support="reported", tree=None, version=None),
                    dict(method="markers", support="supported", tree="YFull", version="12.03-bam"),
                ],
                observations={by_id["E_aadr"]: "G1", by_id["B_bam"]: "G1"},
                crosswalk={by_id["D_pos"]: "G1", by_id["A_pos"]: "G", by_id["B_pos"]: "G1"},
                crosswalk_source="poseidon_yfull_crosswalk.tsv",
                crosswalk_sha256="c" * 64,
            ),
        ]
        for labels_only in (False, True):
            expected = oracle_pairs(panel, calls, system="Y", projection=proj, labels_only=labels_only)
            res = sweep(panel, calls, system="Y", projection=proj, labels_only=labels_only)
            actual = {
                (r["a"], r["b"], r["system"]): (r["relation"], r["finding"])
                for r in table(res, "matches")
            }
            self.assertEqual(actual, expected)
            if not labels_only:
                rows = {(r["a"], r["b"]): r for r in table(res, "matches")}
                # Cross-nomenclature exact match between D (I1-G1) and E (G1)
                self.assertEqual(rows["D", "E"]["relation"], "exact")
                self.assertEqual(rows["D", "E"]["shared"], "G1")
                self.assertEqual(rows["D", "E"]["branch_a"], "I1-G1")
                self.assertEqual(rows["D", "E"]["branch_b"], "G1")
                # Cross-nomenclature nested match between A (R1a1a~ -> G) and E (G1)
                self.assertEqual(rows["A", "E"]["relation"], "nested")
                self.assertEqual(rows["A", "E"]["shared"], "G")
                self.assertEqual(rows["A", "E"]["branch_a"], "R1a1a~")
                # B reconciled cleanly across archive + markers
                self.assertEqual(rows["B", "E"]["relation"], "exact")
                self.assertEqual(rows["B", "E"]["methods"], '["archive","markers"]')
                self.assertEqual(table(res, "summary")[0]["review_people"], 0)
                refs = [r for r in table(res, "references") if r["kind"] == "crosswalk"]
                self.assertEqual(len(refs), 1)
                self.assertEqual(refs[0]["source"], "poseidon_yfull_crosswalk.tsv")
            else:
                # Without projection (literal labels only), D (I1-G1) and E (G1) do NOT match
                self.assertNotIn(("D", "E", "Y"), actual)

    def test_union_cross_panel_and_cli(self):
        ex = ROOT / "examples/lineages"
        union = Panel.read(ex / "union.jsonl")
        union_calls = read(ex / "union-calls.jsonl")
        sources = {
            "east": (Panel.read(ex / "east.jsonl"), read(ex / "east-calls.jsonl")),
            "west": (Panel.read(ex / "west.jsonl"), read(ex / "west-calls.jsonl")),
        }
        expected = oracle_pairs(union, union_calls, sources=sources)
        res_all = sweep(union, union_calls, sources=sources)
        actual = {
            (r["a"], r["b"], r["system"]): (r["relation"], r["finding"])
            for r in table(res_all, "matches")
        }
        self.assertEqual(actual, expected)
        self.assertIn("network_counts", res_all)

        # Cross-panel restricts strictly to disjoint network sets (no pair sharing east or west)
        res_x = sweep(union, union_calls, sources=sources, cross_panel=True)
        for row in table(res_x, "matches"):
            na = set(row["networks_a"].strip("[]").replace('"', "").split(","))
            nb = set(row["networks_b"].strip("[]").replace('"', "").split(","))
            self.assertTrue(na.isdisjoint(nb))
        # In the example union, A is in both east & west, while D/P (east) match B/C/T (west) on mt/Y?
        # Check CLI invocation works end-to-end and rejects invalid option combinations
        with TemporaryDirectory() as tmp:
            out = Path(tmp) / "sweep_out"
            proc = subprocess.run(
                [sys.executable, "-B", "-m", "genetic_network.lineages",
                 ex / "union.jsonl", ex / "union-calls.jsonl",
                 "--source", "east", ex / "east.jsonl", ex / "east-calls.jsonl",
                 "--source", "west", ex / "west.jsonl", ex / "west-calls.jsonl",
                 "--sweep", "--cross-panel", "--out", out],
                check=True, stdout=subprocess.PIPE, text=True,
            )
            self.assertIn('"mode":"sweep"', proc.stdout)
            self.assertTrue((out / "matches.tsv").exists())
            self.assertTrue((out / "dual.tsv").exists())
            self.assertTrue((out / "counts.tsv").exists())
            self.assertTrue((out / "network_counts.tsv").exists())

            # Reject --max-gap with --start and --backward with --sweep
            for bad_args in (
                ["--start", "A", "--max-gap", "180"],
                ["--sweep", "--backward"],
            ):
                bad = subprocess.run(
                    [sys.executable, "-B", "-m", "genetic_network.lineages",
                     ex / "east.jsonl", ex / "east-calls.jsonl", *bad_args, "--out", Path(tmp) / "bad"],
                    stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                )
                self.assertNotEqual(bad.returncode, 0)

    def test_canonical_registry_source_networks_cross_panel(self):
        # Standalone canonical-registry-v1 panel: source_networks on people, zero --source mappings
        rows = fixture()
        net_map = {"A": ["east"], "B": ["east", "west"], "C": ["west"], "D": ["west"], "E": ["south"]}
        for r in rows:
            if r.get("kind") == "person" and r["id"] in net_map:
                r["source_networks"] = net_map[r["id"]]
        panel = Panel(rows)
        calls = [
            header(panel),
            tree("Y"),
            call("A", "G1"),
            call("B", "G1"),
            call("C", "G"),
            call("E", "G1"),
        ]
        res_all = sweep(panel, calls, system="Y")
        self.assertIn("network_counts", res_all)
        all_pairs = {(r["a"], r["b"]): (r["networks_a"], r["networks_b"]) for r in table(res_all, "matches")}
        self.assertEqual(all_pairs["A", "B"], ('["east"]', '["east","west"]'))
        self.assertEqual(all_pairs["A", "C"], ('["east"]', '["west"]'))
        self.assertEqual(all_pairs["A", "E"], ('["east"]', '["south"]'))

        # --cross-panel drops (A, B) (shares east) and (B, C) (shares west), keeping disjoint panel pairs
        res_x = sweep(panel, calls, system="Y", cross_panel=True)
        x_pairs = {(r["a"], r["b"]) for r in table(res_x, "matches")}
        self.assertNotIn(("A", "B"), x_pairs)
        self.assertNotIn(("B", "C"), x_pairs)
        self.assertEqual(x_pairs, {("A", "C"), ("A", "E"), ("B", "E"), ("C", "E")})
        self.assertTrue(len(table(res_x, "network_counts")) >= 3)

        # CLI works end-to-end with zero --source arguments
        with TemporaryDirectory() as tmp:
            p_path = Path(tmp) / "merged.jsonl"
            c_path = Path(tmp) / "lineages.jsonl"
            out = Path(tmp) / "out"
            p_path.write_text("".join(encode(r) + "\n" for r in rows), encoding="utf-8")
            c_path.write_text("".join(encode(r) + "\n" for r in calls), encoding="utf-8")
            proc = subprocess.run(
                [sys.executable, "-B", "-m", "genetic_network.lineages",
                 str(p_path), str(c_path), "--sweep", "--cross-panel", "--system", "Y", "--out", str(out)],
                check=True, stdout=subprocess.PIPE, text=True,
            )
            self.assertIn('"cross_panel":1', proc.stdout)
            self.assertTrue((out / "network_counts.tsv").exists())


if __name__ == "__main__":
    unittest.main()

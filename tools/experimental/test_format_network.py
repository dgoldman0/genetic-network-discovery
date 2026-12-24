"""Unit tests for tools/experimental/format_network.py."""
from __future__ import annotations

import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

TOOLS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TOOLS_DIR.parents[1]
for p in (str(TOOLS_DIR), str(REPO_ROOT)):
    if p not in sys.path:
        sys.path.insert(0, p)

import format_network as fn
from genetic_network.loci import report as loci_report
from genetic_network.model import Panel
from genetic_network.pedigrees.search import Layer


class FormatNetworkTests(unittest.TestCase):
    def test_panel_serializer_roundtrip_and_hold_guard(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            people_p = root / "people.tsv"
            people_p.write_text(
                "id\tmaster_id\tdate\tmean_ce\tassay\treview\tsite\n"
                "P2.AG\tP2\t450-550 CE\t500\t1240k\tnone\tSiteA\n"
                "P1.AG\tP1\t420-520 CE\t470\t1240k\tnone\tSiteA\n"
                "P3.SG\tP3\t460-560 CE\t510\twgs\tnone\tSiteB\n"
                "P4.SG\tP4\t460-560 CE\t510\twgs\tnone\tSiteB\n",
                encoding="utf-8",
            )
            links_p = root / "links.tsv"
            links_p.write_text(
                "a\tb\tchrom\tstart_bp\tend_bp\tstart_cm\tend_cm\tref\n"
                "P2.AG\tP1.AG\t1\t10000000\t25000000\t12.50\t28.75\treview/p1_p2\n",
                encoding="utf-8",
            )
            births_p = root / "births.tsv"
            births_p.write_text(
                "person\tearly\tlate\tsex\tsource\n"
                "P1.AG\t320\t520\tM\tcurated C14\n"
                "P2.AG\t350\t550\tF\tcurated C14\n"
                "P3.SG\t360\t560\tM\tcurated C14\n"
                "P4.SG\t360\t560\tU\tcurated C14\n",
                encoding="utf-8",
            )
            arms_p = root / "arms.tsv"
            arms_p.write_text(
                "a\tb\tevidence\tmarkers\tdetection\tcopy\tparent\tsource\n"
                "P1.AG\tP2.AG\tparent_child\t520000\tNA\tunknown\tP1.AG\tcurated pedigree\n",
                encoding="utf-8",
            )
            holds_p = root / "holds.tsv"
            holds_p.write_text("a\tb\tsource\nP3.SG\tP4.SG\t22-chr duplicate hold\n", encoding="utf-8")

            out = root / "net_out"
            rc = fn.main([
                "panel",
                "--name", "Synthetic Curated Cohort",
                "--build", "GRCh37",
                "--min-cm", "4",
                "--header-meta", "protocol=test-curated-v1",
                "--people", str(people_p),
                "--links", str(links_p),
                "--births", str(births_p),
                "--arms", str(arms_p),
                "--holds", str(holds_p),
                "--out", str(out),
            ])
            self.assertEqual(rc, 0)

            panel = Panel.read(out / "panel.jsonl")
            ev_rows = [json.loads(line) for line in (out / "evidence.jsonl").read_text(encoding="utf-8").splitlines()]
            layer = Layer(panel, ev_rows)
            self.assertEqual(len(panel.people), 4)
            self.assertEqual(len(panel.links), 1)
            self.assertTrue(layer.held(("P3.SG", "P4.SG")))
            self.assertEqual(layer.evidence["P1.AG", "P2.AG"]["parent"], "P1.AG")
            self.assertEqual(layer.births["P4.SG"]["sex"], "?")

            # Fail closed if a measured link crosses a held pair!
            bad_links = root / "bad_links.tsv"
            bad_links.write_text(
                "a\tb\tchrom\tstart_bp\tend_bp\tstart_cm\tend_cm\tref\n"
                "P3.SG\tP4.SG\t2\t1000000\t9000000\t5.0\t20.0\tbad/held\n",
                encoding="utf-8",
            )
            with self.assertRaises(ValueError):
                fn.main([
                    "panel", "--name", "Bad", "--people", str(people_p),
                    "--links", str(bad_links), "--holds", str(holds_p), "--out", str(root / "bad_out"),
                ])

    def test_ancibd_screens_formatter_both_dialects_and_loci_roundtrip(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            people_p = root / "people.tsv"
            people_p.write_text(
                "id\tmaster_id\tdate\tmean_ce\tassay\treview\n"
                "P1.AG\tP1\t400-500 CE\t450\t1240k\tnone\n"
                "P2.AG\tP2\t400-500 CE\t450\t1240k\tnone\n"
                "P3.SG\tP3\t400-500 CE\t450\twgs\tnone\n",
                encoding="utf-8",
            )
            net_out = root / "net"
            fn.main(["panel", "--name", "AncTest", "--people", str(people_p), "--out", str(net_out)])

            # Dialect 1: native ancIBD ch_all.tsv (Morgans + n_snp)
            anc1 = root / "ch_all.tsv"
            anc1.write_text(
                "iid1\tiid2\tch\tStartBP\tEndBP\tStartM\tEndM\tlengthM\tn_snp\n"
                "P1\tP2\t1\t10000000\t26000000\t0.1500\t0.3200\t0.1700\t4500\n"
                "P1\tP2\t2\t5000000\t9000000\t0.0500\t0.1000\t0.0500\t900\n"  # < 8 cM -> filtered
                "P1\tOUTSIDE\t1\t10000000\t26000000\t0.1500\t0.3200\t0.1700\t4500\n",  # unknown -> skipped
                encoding="utf-8",
            )
            # Dialect 2: Stage-3 summary table (pair column + cM + state + density)
            anc2 = root / "stage3_ibd.tsv"
            anc2.write_text(
                "pair\tengine\tchrom\tstart_bp\tend_bp\tstart_cm\tend_cm\tlen_cm\tn_snps\tstate\n"
                "P1 x P3\tancIBD_v0.8\t1\t12000000\t24000000\t17.0\t30.0\t13.0\t3500\tIBD1\n"
                "P2 x P3\tancIBD_v0.8\t1\t12000000\t25000000\t17.0\t31.0\t14.0\t3800\tIBD1\n"
                "P2 x P3\tancIBD_v0.8\t3\t1000000\t9000000\t10.0\t22.0\t12.0\t1200\tIBD1\n",  # density 100 < 220 -> filtered
                encoding="utf-8",
            )

            scr_out = root / "screens"
            rc = fn.main([
                "ancibd-screens",
                "--panel", str(net_out / "panel.jsonl"),
                "--ancibd", str(anc1),
                "--ancibd", str(anc2),
                "--source", "ancIBD_v0.8",
                "--match-master-id",
                "--min-cm", "8.0",
                "--min-snp-density", "220",
                "--on-unknown", "skip",
                "--out", str(scr_out),
            ])
            self.assertEqual(rc, 0)

            screens = [json.loads(line) for line in (scr_out / "screens.jsonl").read_text(encoding="utf-8").splitlines()]
            self.assertEqual(len(screens), 3)

            # Round-trip directly into genetic_network.loci.report()!
            panel = Panel.read(net_out / "panel.jsonl")
            tables = loci_report(panel, screens=screens)
            loci_rows = tables["loci"][0]
            triples = [r for r in loci_rows if r["size"] == 3]
            self.assertEqual(len(triples), 1)
            self.assertEqual(triples[0]["basis"], "screen")
            self.assertEqual(triples[0]["source"], "ancIBD_v0.8")
            self.assertEqual(triples[0]["length_cm"], "13")


if __name__ == "__main__":
    unittest.main()

"""Read-only interval inversion, including hidden, held and disconnected comparisons."""
import csv
from itertools import combinations
from pathlib import Path
import sqlite3
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from genetic_network.journal import transaction
from genetic_network.loci import report
from genetic_network.model import Panel, decode, encode


def panel_rows():
    yield dict(kind="panel", schema=1, name="toy", build="test", min_cm="4")
    for i, who in enumerate("ABCDEFR"):
        year = 100 + 250*i
        yield dict(kind="person", id=who, assay=who, mean_ce=year, site="s"+who,
                   root=False, reserved=who=="R", date=f"{year} CE" if who!="D" else "undated",
                   review="ok")
    for k, (a,b) in enumerate(combinations("ABCD", 2)):
        yield dict(kind="link", a=b, b=a, span=[1, 101+k, 400-k, str(k), "9"],
                   ref=a+b, network="map")
    yield dict(kind="link", a="A", b="R", span=[1, 1, 700, 0, 30], ref="reserved")


class Loci(unittest.TestCase):
    def setUp(self):
        self.rows = list(panel_rows())
        self.panel = Panel(self.rows)

    def arm(self, ab, evidence="recorded"):
        return dict(kind="arm", release=self.panel.digest, a=ab[0], b=ab[1], source="toy",
                    evidence=evidence, markers=None, detection=None, copy="unknown", parent="unknown")

    def screen(self, ab):
        return dict(release=self.panel.digest, build="test", source="study", a=ab[0], b=ab[1],
                    ref=ab, span=[2, 100, 400, "1", "7"])

    def test_every_arm_has_the_same_intersection(self):
        before = list(self.panel.links)
        tables = report(self.panel)
        self.assertEqual(before, self.panel.links)
        summary, = tables["summary"][0]
        self.assertEqual([summary[k] for k in ("people","measured","pairs","triples","quartets")],
                         [6, 6, 6, 4, 1])
        groups = tables["loci"][0]
        q, = [r for r in groups if r["size"]==4]
        self.assertEqual((q["start_bp"], q["end_bp"], q["length_cm"], q["gap_years"]),
                         (106, 395, "4", "NA"))
        self.assertEqual({a+b:r for a,b,r in decode(q["references"])},
                         {a+b:a+b for a,b in combinations("ABCD", 2)})
        self.panel.links.reverse()
        self.assertEqual(tables, report(self.panel))
        self.assertEqual(len(report(self.panel, region=(1, 106, 106))["loci"][0]), 11)
        self.assertEqual(report(self.panel, region=(1, 105, 105))["summary"][0][0]["quartets"], 0)
        self.assertEqual(len(report(self.panel, max_size=2)["loci"][0]), 6)
        self.assertEqual(report(self.panel, region=(2,1,300))["loci"][0], [])

    def test_no_mixed_maps_disjoint_arms_or_short_overlaps(self):
        for change in (dict(network="other"), dict(span=[2, 101, 301, 5, 9]),
                       dict(span=[1, 450, 500, 5, 9]), dict(span=[1, 110, 300, "5.01", 12])):
            rows = list(self.rows)
            rows[-2] = dict(rows[-2], **change)
            self.assertEqual(report(Panel(rows))["summary"][0][0]["quartets"], 0)

    def test_map_id_groups_same_map_evidence_across_networks(self):
        rows = list(self.rows)
        for i in range(len(rows)):
            if rows[i].get("kind") == "link" and rows[i]["ref"] != "reserved":
                rows[i] = dict(rows[i], network="main_a", map_id="grch37_1240k_std")
        # Move one link to an evidence layer with a different network label on the same map_id.
        rows[-2] = dict(rows[-2], network="evidence_b", map_id="grch37_1240k_std")
        panel = Panel(rows)
        self.assertEqual(report(panel)["summary"][0][0]["quartets"], 1)
        q, = [r for r in report(panel)["loci"][0] if r["size"] == 4]
        self.assertEqual(q["source"], "grch37_1240k_std")
        # Link provenance in link_sources remains distinct per source network.
        self.assertEqual({panel.link_sources[lk] for lk in panel.links if lk.ref != "reserved"},
                         {"main_a", "evidence_b"})
        # Distinct map_id blocks intersection even when network matches.
        bad_map = list(rows)
        bad_map[-2] = dict(bad_map[-2], network="main_a", map_id="grch37_pacific_offset")
        self.assertEqual(report(Panel(bad_map))["summary"][0][0]["quartets"], 0)
        # Blank map_id fails closed on load.
        blank = list(rows)
        blank[-2] = dict(blank[-2], map_id="")
        with self.assertRaises(ValueError):
            Panel(blank)

    def test_separate_screens_and_stable_witnesses(self):
        extra = [self.screen(p) for p in ("AB","AE","BE")]
        combined = report(self.panel, screens=extra)
        self.assertEqual(combined, report(self.panel, screens=reversed(extra)))
        self.assertEqual(report(self.panel)["summary"][0][0]["screened"], 0)
        group, = [g for g in combined["loci"][0] if g["basis"]=="screen" and g["size"]==3]
        self.assertEqual(decode(group["people"]), list("ABE"))
        self.assertEqual(group["gap_years"], 900)
        self.assertEqual(len(report(self.panel, screens=extra[1:])["loci"][0]), 13)
        for k in ("release", "build", "a"):
            with self.assertRaises(ValueError):
                report(self.panel, screens=[dict(extra[0], **{k:"unknown"})])
        with self.assertRaises(ValueError):
            report(self.panel, screens=extra+[dict(extra[0],a="B",b="A")])
        # A second AB interval covers the same four-way intersection.
        panel = Panel(self.rows+[dict(kind="link", network="map", ref="other",
                                     a="A", b="B", span=[1, 1, 800, 0, 20])])
        self.assertEqual(report(panel)["summary"][0][0]["quartets"], 1)

    def test_hiding_and_holds_cover_both_sources(self):
        for mode in (dict(hide=[("A","B")]),dict(records=[self.arm("BA","hold")])):
            tables = report(self.panel, screens=[self.screen("AB")], **mode)
            self.assertEqual(tables["summary"][0][0]["screened"], 0)
            self.assertTrue(all(not set("AB") <= set(decode(r["people"])) for r in tables["loci"][0]))
        self.assertEqual(report(self.panel, records=[self.arm("EF","lead")])["summary"][0][0]["pairs"], 6)
        with self.assertRaises(ValueError):
            report(self.panel, screens=[self.screen("AR")])

    def test_family_blocks_unknown_and_reviewed_dates(self):
        blocks = [dict(person=x, release=self.panel.digest, family="BC" if x in "BC" else x)
                  for x in "ABCDEF"]
        records = [self.arm("AE"), self.arm("BE","parent_child")]
        dates = [dict(release=self.panel.digest, person="D", kind="birth",
                      early="50", late="60", age_min="0", age_max="0", source="test")]
        full = report(self.panel, records=records, dates=dates, blocks=blocks)
        q, = [r for r in full["loci"][0] if r["size"]==4]
        self.assertEqual((q["distinct_families"], q["dated"], q["gap_years"]), (2,4,440))
        out = report(self.panel, records=records, blocks=blocks, independent=True)
        self.assertEqual(len(out["loci"][0]), 3)
        self.assertEqual(len(out["intervals"][0]), 6)
        with self.assertRaises(ValueError):
            report(self.panel, blocks=blocks[:-1])
        with self.assertRaises(ValueError):
            report(self.panel, dates=[dict(dates[0],release="unknown")])

    def test_cli_read_only_and_empty_export(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            panel, state, output = root/"panel", root/"register", root/"inventory"
            panel.write_text("".join(encode(r)+"\n" for r in self.rows))
            with self.assertRaises(sqlite3.Error):
                report(self.panel, state=state)
            self.assertFalse(state.exists())
            with transaction(state, self.panel):
                pass
            original = panel.read_bytes(), state.read_bytes()
            cmd = [sys.executable,"-BS","-m","genetic_network.loci",panel,"--state",state,
                   "--region","7","100","200","--out",output]
            subprocess.run(cmd, check=True, capture_output=True)
            with (output/"loci.tsv").open() as f:
                self.assertEqual(len(list(csv.reader(f, delimiter="\t"))), 1)
            self.assertNotEqual(subprocess.run(cmd,capture_output=True).returncode, 0)
            self.assertEqual(original, (panel.read_bytes(), state.read_bytes()))

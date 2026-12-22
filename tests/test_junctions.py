"""Check the optional partner inventory independently of marker fits."""
import csv
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from genetic_network.journal import transaction
from genetic_network.loci import report
from genetic_network.model import Panel, encode


def panel_rows():
    rows = [dict(kind="panel", schema=1, name="example", build="test", min_cm=4)]
    rows.extend(dict(kind="person", id=p, assay=p, mean_ce=500, date="500 CE", review="test",
                     root=False, reserved=p=="X") for p in "ABCDX")
    for who in "AB":
        for partner, span in (("C", [1, 1, 90, 0, 9]), ("D", [1, 110, 200, 11, 20])):
            rows.append(dict(kind="link", a=partner, b=who, span=span, network="map", ref=who+partner))
    rows.append(dict(rows[-1], a="X"))
    return rows


class Junctions(unittest.TestCase):
    def setUp(self):
        self.rows = panel_rows()
        self.panel = Panel(self.rows)

    def evidence(self, people, kind):
        return dict(release=self.panel.digest, kind="arm", source="test", a=people[0], b=people[1],
                    evidence=kind, markers=None, detection=None, copy="unknown", parent="unknown")

    def test_gap_only_region_preserves_arms_and_defaults(self):
        before = report(self.panel)
        self.assertNotIn("junctions", before)
        self.assertFalse(report(self.panel, junctions="1.99")["junctions"][0])
        result = report(self.panel, junctions="2")
        for name in ["loci", "intervals", "people"]:
            self.assertEqual(before[name], result[name])
        changes = result["junctions"][0]
        self.assertEqual({(r["focal"], r["left"], r["right"], r["gap_cm"]) for r in changes},
                         {("A","C","D","2"), ("B","C","D","2")})
        again = report(self.panel, junctions=2, region=(1, 99, 100))
        self.assertFalse(again["intervals"][0])
        self.assertEqual(again["junctions"][0], changes)
        repeated, = again["recurrences"][0]
        self.assertEqual((repeated["first_bp"], repeated["last_bp"]), (90, 110))
        self.assertFalse(report(self.panel, junctions=2, region=(1, 1, 89))["junctions"][0])
        self.panel.links.reverse()
        self.assertEqual(report(self.panel, junctions=2), result)

    def test_crossing_order_and_eligibility(self):
        for fields in (dict(network="elsewhere"), dict(span=[2, 110, 200, 11, 20]),
                       dict(span=[1, 110, 200, 11, 14]), dict(span=[1, 20, 80, 2, 8]),
                       dict(span=[1, 110, 200, 7, 20])):
            rows = list(self.rows)
            rows[7] = dict(rows[7], **fields)
            result = report(Panel(rows), junctions=2)
            self.assertFalse(any(r["focal"] == "A" for r in result["junctions"][0]))
        for v in ("-1", "Infinity", "NaN"):
            with self.assertRaises(ValueError):
                report(self.panel, junctions=v)

    def test_screens_overlap_touch_and_provenance(self):
        def screen(person, span):
            return dict(a="A", b=person, release=self.panel.digest, build="test",
                        ref="extra"+person, source="map", span=span)
        for start, gap, description in ((7, "-2", "overlap"), (9, "0", "touch")):
            items = [screen("C", [1, 1, 90, 0, 9]), screen("D", [1, 10*start, 210, start, 21])]
            result = report(self.panel, junctions=0, screens=items)
            row, = result["junctions"][0]
            self.assertEqual((row["basis"], row["geometry"], row["gap_cm"]), ("screen", description, gap))
            self.assertEqual(result, report(self.panel, junctions=0, screens=reversed(items)))

    def test_all_pairs_hidden_held_and_independent(self):
        for opts in (dict(records=[self.evidence("CD","hold")]), dict(hide=[("C","D")]),
                     dict(records=[self.evidence("CD","recorded")], independent=True)):
            self.assertFalse(report(self.panel, junctions=2, **opts)["junctions"][0])
        for opts in (dict(records=[self.evidence("BA","hold")]), dict(hide=[("A","B")]),
                     dict(records=[self.evidence("AB","recorded")], independent=True)):
            r = report(self.panel, junctions=2, **opts)
            self.assertEqual(len(r["junctions"][0]), 2)
            self.assertFalse(r["recurrences"][0])

    def test_register_and_cli(self):
        with TemporaryDirectory() as temp:
            path = Path(temp)
            panel, state, out = path/"panel", path/"register", path/"inventory"
            panel.write_text("".join(encode(x)+"\n" for x in self.rows))
            with transaction(state, self.panel):
                pass
            original = panel.read_bytes(), state.read_bytes()
            cmd = [sys.executable, "-BS", "-m", "genetic_network.loci", panel, "--junctions", "2",
                   "--state", state, "--out", out]
            subprocess.run(cmd, check=True, capture_output=True)
            with (out/"junctions.tsv").open() as stream:
                self.assertEqual(len(list(csv.DictReader(stream, delimiter="\t"))), 2)
            self.assertNotEqual(subprocess.run(cmd, capture_output=True).returncode, 0)
            self.assertEqual(original, (panel.read_bytes(), state.read_bytes()))

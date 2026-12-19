import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from genetic_network.model import Panel, encode
from genetic_network.reconsider import ranked, reconcile, review, signals, strength
from genetic_network.workflow import run
from tests.test_engine import example, response


METHODS = {name: {"version": "v1", "modes": ["all", "tv"]} for name in ("M", "N")}


def link(a, b, ref, span=(1, 100, 220, 10, 22)):
    return dict(kind="link", a=a, b=b, span=list(span), ref=ref)


def fixture():
    rows = example() + [link("X", "Z", "c"), link("X", "Y", "b", (1, 180, 300, 18, 30)),
                        link("Y", "X", "a", (1, 190, 310, 19, 31)),
                        link("R", "Y", "d"), link("Z", "R", "e")]
    rows[2].update(source_id="original", source_assay="capture")
    return rows


def returned(task):
    modes = json.loads(task["modes"])
    return dict(task, modes=modes, source="fixture", source_sha256="a"*64,
                calls={mode: dict(category="first", raw="PC") for mode in modes})


class ReconsiderTest(unittest.TestCase):
    def setUp(self):
        self.panel = Panel(fixture())

    def test_witness_younger_reserved_multiple_intersections_and_exact_boundary(self):
        result = review(self.panel, methods=METHODS)
        one, = result["suggestions"][0]
        self.assertEqual((one["a"], one["b"], one["contacts"], one["longest_cm"]), ("Y", "Z", 1, 4))
        row, = result["witnesses"][0]
        self.assertEqual((row["contact"], row["left"], row["right"]), ("X", "b", "c"))
        self.assertEqual(len(result["requests"][0]), 2)
        task = result["requests"][0][0]
        self.assertEqual((task["a_source"], task["a_source_assay"]), ("original", "capture"))

    def test_graph_rebuilt_before_ranking(self):
        links = self.panel.links
        found = signals(links, 4, hidden=("Y", "X"), excluded={"R"})
        self.assertEqual(found, {})
        extended = Panel(fixture() + [link("Y", "Z", "f")])
        self.assertFalse(signals(extended.links, 4, excluded={"R"}))
        found = signals(extended.links, 4, hidden=("X", "Y"), excluded={"R"})
        self.assertEqual(ranked(found), [("X", "Y")])
        self.assertEqual(strength(found["X", "Y"]), (1, 12, 1))

    def test_physical_overlap_and_ties(self):
        p = Panel(example() + [link("X", "Z", "f"), link("X", "Y", "g", (1, 220, 300, 10, 22)),
                               link("X", "R", "h", (2, 100, 220, 10, 22))])
        found = signals(p.links, 4)
        self.assertTrue(all(strength(c) == (0, 0, 1) for c in found.values()))
        self.assertEqual(ranked(found), [("R", "Y"), ("R", "Z"), ("Y", "Z")])
        self.assertRaises(ValueError, signals, p.links, 0)

    def test_reconcile(self):
        for expected, calls in [("close", ["first", "second"]), ("through_third", ["third", "second"]),
                                ("identity", ["identity", "third"]), ("conflict", ["unrelated", "first"]),
                                ("ambiguous", ["ambiguous", "unrelated"]), ("unrelated", ["unrelated"]),
                                ("missing", ["missing", "second"])]:
            self.assertEqual(reconcile(calls), expected)
        self.assertRaises(ValueError, reconcile, ["unknown"])

    def test_revisions_reuse_and_conflicts(self):
        m, n = map(returned, review(self.panel, methods=METHODS)["requests"][0])
        done = review(self.panel, methods=METHODS, records=[m, m, n])
        self.assertEqual(done["suggestions"][0][0]["unanimous_degree"], "first")
        self.assertEqual(done["requests"][0], [])
        methods = dict(METHODS, M=dict(METHODS["M"], version="v2"))
        new = review(self.panel, methods=methods, records=[m, n])
        task, = new["requests"][0]
        self.assertNotEqual(task["request"], m["request"])
        self.assertEqual(new["suggestions"][0][0]["status"], "missing")
        updated = returned(task)
        updated["calls"]["tv"].update(category="unrelated", raw="U")
        now = review(self.panel, methods=methods, records=[m, n, updated])
        self.assertEqual(len(now["history"][0]), 3)
        self.assertEqual(now["suggestions"][0][0]["status"], "conflict")
        for invalid in [dict(m, calls={}), dict(m, a_source="wrong"), dict(m, release="0"*64),
                        dict(m, source="changed"), dict(m, source_sha256="truncated")]:
            self.assertRaises(ValueError, review, self.panel, methods=METHODS, records=[m, invalid])

    def test_read_only_state_and_cli(self):
        rows = example()+[link("X", "Z", "source")]
        panel = Panel(rows)
        with TemporaryDirectory() as folder:
            path = Path(folder)
            state = path/"test.sqlite"
            task, = run(panel, person="P", state=state)["queue"][0]
            run(panel, person="P", state=state, returns=[response(task)])
            before = state.read_bytes()
            (path/"panel").write_text("".join(encode(r)+"\n" for r in rows))
            (path/"methods").write_text(encode(METHODS))
            task = review(panel, state=state, methods=METHODS)["requests"][0][0]
            (path/"calls").write_text(encode(returned(task))+"\n")
            subprocess.run([sys.executable, "-B", "-m", "genetic_network", "reconsider", path/"panel",
                            "--methods", path/"methods", "--state", state, "--evidence", path/"calls",
                            "--out", path/"out"], check=True, capture_output=True)
            self.assertEqual(len((path/"out/requests.tsv").read_text().splitlines()), 2)
            self.assertEqual(before, state.read_bytes())
            self.assertFalse(review(panel, methods=METHODS)["suggestions"][0])

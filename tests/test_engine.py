import copy
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from genetic_network.workflow import run
from genetic_network.model import Panel
from genetic_network.review import decide, PROTOCOL


def person(name, year, root=False, reserved=False):
    return dict(kind="person", id=name, date=str(year), mean_ce=year,
                root=root, reserved=reserved, assay="test", review="none")


def proposal(a, b, span, seeds=None):
    return dict(kind="proposal", origin=a, target=b, source="synthetic",
                span=span, peers=5, seeds=seeds or [])


def example():
    return [dict(kind="panel", schema=1, build="GRCh37", name="test", min_cm=4),
            person("X", 1000, root=True), person("Y", 800), person("Z", 600),
            person("R", 700, reserved=True), dict(kind="participant", id="P"),
            dict(kind="participant", id="Q"), dict(kind="participant", id="N"),
            dict(kind="entry", origin="X", a="P", b="Q", seed="t1", span=[1,100,220,10,22]),
            proposal("X","Y",[1,100,220,10,22],["t1"]),
            proposal("Y","Z",[1,160,280,16,28]),
            proposal("X","R",[1,100,220,10,22])]


def obs(**changes):
    return dict(dict(in_n=100, in_tv=20, in_diff=15, in_diff_tv=3,
                     out_n=1000, out_tv=200, out_diff=250, out_diff_tv=50), **changes)


def response(task, span=None):
    return dict(request=task["request"], source="synthetic fixture", source_sha256="b"*64,
                build="GRCh37", protocol=PROTOCOL, complete=True,
                origin=task["origin"], target=task["target"], origin_assay="test", target_assay="test",
                tracts=[dict(segment="test1", span=span or [1,150,270,15,27], check=obs(), audit=obs())])


class NetworkTest(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.state = Path(self.tmp.name)/"test.sqlite"
        self.panel = Panel(example())

    def go(self, *returns, person=None):
        return run(self.panel, person=person, state=self.state, returns=returns)

    def test_peer_threshold_ranks_new_work_only(self):
        records = example()
        records.append(dict(proposal("X", "Z", [1,100,220,10,22], ["t1"]), peers=8))
        panel = Panel(records)
        for person in (None, "P"):
            default = run(panel, person=person)
            self.assertEqual(default, run(panel, person=person, peer_threshold=5))
            self.assertEqual([q["target"] for q in default["queue"][0]], ["Y", "Z"])
            changed = run(panel, person=person, peer_threshold=8)
            self.assertEqual([q["target"] for q in changed["queue"][0]], ["Z", "Y"])
        issued = run(panel, state=self.state, limit=1)["queue"][0][0]
        repeated = run(panel, state=self.state, limit=1, peer_threshold=8)["queue"][0][0]
        self.assertEqual(issued["request"], repeated["request"])
        for invalid in (-1, 2.5, True):
            with self.assertRaisesRegex(ValueError, "peer threshold"):
                run(panel, peer_threshold=invalid)

    def test_handoff_both_modes_and_retry(self):
        task, = self.go(person="P")["queue"][0]
        self.assertEqual(task["status"], "issued")
        pending, = self.go()["queue"][0]
        self.assertEqual(pending["status"], "pending")
        self.assertEqual(task["request"], pending["request"])
        first = response(task)
        new, = self.go(first, person="P")["queue"][0]
        self.assertEqual((new["origin"], new["target"], new["shared_cm"]), ("Y", "Z", "6"))
        self.assertEqual(self.go(first)["queue"][0][0]["status"], "pending")
        done = self.go(response(new, [1,180,300,18,30]), person="P")
        self.assertEqual(done["routes"][0][-1]["path"], "X>Y>Z")
        self.assertEqual(done["routes"][0][-1]["start_cm"], "18")
        self.assertEqual(done["routes"][0][-1]["end_cm"], "22")
        self.assertEqual(done["queue"][0], [])
        self.assertEqual(self.go()["summary"][0][0]["completed"], 2)

    def test_overlap_applies_to_entire_path(self):
        first, = self.go()["queue"][0]
        second, = self.go(response(first))["queue"][0]
        last = response(second, [1,190,310,19,31])
        self.assertEqual(len(self.go(last, person="Q")["routes"][0]), 2)
        self.assertEqual(len(self.go()["routes"][0]), 3)

    def test_different_chromosome_or_physical_region(self):
        for span in ([2,150,270,15,27], [1,300,420,15,27]):
            state = Path(self.tmp.name)/str(span[0])
            task, = run(self.panel, state=state)["queue"][0]
            directed = run(self.panel, state=state, person="Q", returns=[response(task, span)])
            self.assertFalse(directed["queue"][0])
            self.assertEqual(run(self.panel, state=state)["queue"][0][0]["origin"], "Y")

    def test_wrong_or_conflicting_return_rolls_back(self):
        task, = self.go()["queue"][0]
        good = response(task)
        for k, v in (("origin", "Z"), ("target_assay", "other"), ("build", "GRCh38"),
                     ("request", "other"), ("source_sha256", "unknown"), ("complete", False),
                     ("protocol", "unregistered")):
            with self.assertRaises(ValueError):
                self.go(good, dict(good, **{k:v}))
            self.assertEqual(self.go()["queue"][0][0]["status"], "pending")
        self.go(good)
        with self.assertRaises(ValueError):
            self.go(dict(good, tracts=[]))
        self.assertEqual(self.go()["queue"][0][0]["origin"], "Y")

    def test_separate_failed_sparse_and_empty(self):
        for case in ("fail", "sparse", "no_tract"):
            state = Path(self.tmp.name)/case
            task, = run(self.panel, state=state)["queue"][0]
            msg = response(task)
            if case == "fail":
                # A pass on one segment's first test cannot rescue a different segment.
                x = msg["tracts"][0]
                y = dict(x, segment="test2", span=[1,400,520,40,52], check=obs(in_diff_tv=5))
                x["audit"] = obs(in_diff=23)
                msg["tracts"].append(y)
            elif case == "sparse":
                msg["tracts"][0]["check"] = obs(in_tv=5)
            else:
                msg["tracts"] = []
            end = run(self.panel, state=state, returns=[msg])
            self.assertEqual(end["reviews"][0][0]["status"], case)
            self.assertFalse(end["queue"][0])
            self.assertEqual(len(end["routes"][0]), 1)

    def test_signed_counts_and_thresholds(self):
        self.assertEqual(decide(obs(in_diff=22.5)), "fail")
        self.assertEqual(decide(obs(in_diff_tv=5)), "fail")
        self.assertEqual(decide(obs(in_n=29, in_diff=6)), "sparse")
        self.assertEqual(decide(obs()), "pass")
        for row in (obs(in_diff=-1), obs(in_tv=105), obs(in_diff=2), obs(out_diff="NaN")):
            with self.assertRaises(ValueError):
                decide(row)

    def test_invalid_tracts(self):
        task, = self.go()["queue"][0]
        for span in ([1,100,220,0,11], [6,26000000,29000000,16,30], [1,300,200,16,30]):
            with self.assertRaises(ValueError):
                self.go(response(task, span))
        bad = response(task)
        bad["tracts"].append(copy.deepcopy(bad["tracts"][0]))
        with self.assertRaises(ValueError):
            self.go(bad)

    def test_empty_unknown_and_held(self):
        self.assertFalse(self.go(person="N")["routes"][0])
        self.assertEqual(self.go()["summary"][0][0]["eligible"], 1)
        with self.assertRaises(ValueError):
            self.go(person="missing")
        with self.assertRaises(ValueError):
            run(self.panel, root="R")
        with self.assertRaises(ValueError):
            run(self.panel, limit=0)

    def test_mismatched_release_and_invalid_panel(self):
        self.go()
        revised = example()
        revised[0]["name"] = "updated input"
        with self.assertRaises(ValueError):
            run(Panel(revised), state=self.state)
        for bad in (proposal("Z","Y",[2,20,100,0,12]), example()[-1]):
            with self.assertRaises(ValueError):
                Panel(example()+[bad])

    def test_date_order_and_cycles(self):
        rows = example() + [person("W", 1000), person("V", 1000), person("later", 1100)]
        for a,b in (("X","W"),("W","V"),("V","X"),("later","X")):
            rows.append(dict(kind="link", a=a, b=b, span=[1,100,220,10,22], ref="test"))
        for start in (None, "P"):
            results = run(Panel(rows), person=start)
            self.assertEqual(len(results["routes"][0]), 3)

    def test_directed_choice_beats_wider_unrelated_overlap(self):
        rows = example() + [person("W", 700), proposal("X", "W", [1,100,220,10,22])]
        rows[9]["span"] = [1,170,290,17,29]
        result = run(Panel(rows), person="Q", limit=1)
        self.assertEqual(result["queue"][0][0]["target"], "Y")
        self.assertEqual(result["queue"][0][0]["shared_cm"], "5")

from contextlib import closing
from hashlib import sha256
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
import unittest

from genetic_network.automation import advance
from genetic_network.journal import snapshot
from genetic_network.model import Panel, encode
from genetic_network.observations import filename, identity
from genetic_network.placement import placements
from genetic_network.workflow import run
from tests.test_engine import example, obs, person, proposal, response


class AutomationTest(unittest.TestCase):
    def setUp(self):
        self.temp = TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.work = Path(self.temp.name)
        self.state = self.work/"review.sqlite"
        self.folder = self.work/"files"
        self.folder.mkdir()
        self.panel = Panel(example())

    def path(self, who):
        p = next(p for p in self.panel.candidates.values() if p.target == who)
        return self.folder/filename(self.panel,p), p

    def supply(self, who, span=None, **changes):
        path, p = self.path(who)
        tracts = [dict(segment="test1", span=span or [1,150,270,15,27], check=obs(), audit=obs())]
        data = dict(**identity(self.panel,p), source="synthetic", complete=True, tracts=tracts)
        data.update(changes)
        path.write_bytes((encode(data)+"\r\n").encode())
        return sha256(path.read_bytes()).hexdigest()

    def go(self, rounds=5, **kwargs):
        return advance(self.panel, state=self.state, observations=self.folder, rounds=rounds, **kwargs)

    def test_wait_resume_and_round_limit(self):
        self.path("R")[0].write_text("reserved")
        self.path("Z")[0].write_text("not yet eligible")
        result = self.go()
        self.assertEqual(result["summary"][0][0]["stop"], "waiting")
        self.assertEqual(len(result["rounds"][0]), 1)
        self.assertEqual(self.go()["queue"][0],result["queue"][0])
        digest = self.supply("Y")
        next_round = self.go(rounds=1)
        self.assertEqual(next_round["attempts"][0][0]["sha256"], digest)
        self.assertEqual(next_round["summary"][0][0]["stop"], "budget")
        self.assertFalse(next_round["pairs"][0])
        with self.assertRaises(ValueError):
            self.go()
        pending, done = snapshot(self.state,self.panel)
        self.assertEqual((len(pending),len(done)), (0,1))
        self.supply("Z", [1,180,300,18,30])
        end = self.go(person="Q")
        self.assertEqual(end["summary"][0][0]["stop"],"exhausted")
        self.assertEqual(end["routes"][0][-1]["path"], "X>Y>Z")
        self.assertEqual(end["routes"][0][-1]["start_cm"], "18")
        self.assertEqual(self.go()["rounds"][0], [])

    def test_one_call_and_reserved_files(self):
        self.path("R")[0].write_text("unusable")
        self.supply("Y")
        self.supply("Z",tracts=[])
        result = self.go()
        self.assertEqual([(r["round"],r["target"],r["outcome"]) for r in result["attempts"][0]],
                         [(1,"Y","pass"),(2,"Z","no_tract")])
        self.assertFalse(result["queue"][0])

    def test_rollback_only_bad_round(self):
        self.supply("Y")
        self.supply("Z", complete=False)
        with self.assertRaises(ValueError):
            self.go()
        pending, done = snapshot(self.state,self.panel)
        self.assertEqual((len(pending),len(done)), (0,1))
        self.supply("Z")
        self.assertEqual(self.go()["summary"][0][0]["returned"], 1)

    def test_partial_returns_and_unique_samples(self):
        self.panel = Panel(example()+[person("W",700),proposal("X","W",[1,100,220,10,22])])
        first = self.go()
        self.assertEqual(len(first["pairs"][0]),2)
        self.assertEqual({r["person"]:r["pairs"] for r in first["samples"][0]}, {"X":2,"Y":1,"W":1})
        self.supply("Y")
        self.supply("W", complete=False)
        with self.assertRaises(ValueError):
            self.go()
        pending, done = snapshot(self.state,self.panel)
        self.assertEqual((len(pending),len(done)),(2,0))
        self.path("W")[0].unlink()
        result = self.go(limit=2)
        self.assertEqual([r["returned"] for r in result["rounds"][0]], [1,0])
        self.assertEqual([r["target"] for r in result["queue"][0]], ["W","Z"])
        self.assertEqual(result["summary"][0][0]["stop"], "waiting")

    def test_unavailable_wrong_or_incomplete(self):
        for options in (dict(rounds=0),dict(limit=0)):
            with self.assertRaises(ValueError):
                self.go(**options)
        with self.assertRaises(ValueError):
            advance(self.panel, state=None, observations=self.folder)
        run(self.panel,state=self.state,person="N")
        for k,v in (("release","other"), ("build","GRCh38"), ("a_assay","other"), ("b","Z"),
                    ("protocol","unknown"), ("scope","window"), ("complete",False), ("result","pass")):
            self.supply("Y",**{k:v})
            with self.assertRaises(ValueError):
                self.go()
        self.assertEqual(snapshot(self.state,self.panel),([],{}))
        with self.assertRaises(ValueError):
            advance(self.panel, state=self.state, observations=self.work/"absent")

    def test_interval_specific_and_shared_reuse(self):
        self.panel = Panel(example()+[proposal("X","Y",[2,100,220,10,22])])
        first, = run(self.panel,state=self.state,person="P")["queue"][0]
        self.supply("Y", [2,100,240,10,24])
        result = self.go(person="P")
        self.assertEqual(result["attempts"][0][0]["request"], first["request"])
        self.assertEqual(len(result["routes"][0]),1)
        self.assertFalse(self.go(person="Q")["attempts"][0])
        self.assertEqual([r["target"] for r in run(self.panel,state=self.state)["queue"][0]], ["Z"])

    def test_one_file_answers_multiple_open_windows(self):
        self.panel = Panel(example()+[proposal("X","Y",[2,100,220,10,22])])
        self.assertEqual(len(run(self.panel,state=self.state)["queue"][0]), 2)
        waiting = self.go(person="P")
        self.assertEqual(len(waiting["pairs"][0]),1)
        self.assertEqual(len(waiting["pairs"][0][0]["requests"].split(",")),2)
        self.supply("Y",tracts=[])
        end = self.go(person="Q")
        self.assertEqual(end["summary"][0][0]["returned"],1)
        self.assertEqual(len(end["reviews"][0]),2)
        self.assertEqual(run(self.panel,state=self.state)["queue"][0],[])

    def test_window_return_cannot_cover_or_conflict_with_survey(self):
        self.panel = Panel(example()+[proposal("X","Y",[2,100,220,10,22])])
        first, = run(self.panel,state=self.state,person="P")["queue"][0]
        result = self.go(returns=[response(first)])
        self.assertEqual({r["target"] for r in result["queue"][0]}, {"Y","Z"})
        self.supply("Y",tracts=[])
        with self.assertRaisesRegex(ValueError, "conflicts"):
            self.go()
        self.supply("Y")
        self.assertEqual(self.go()["summary"][0][0]["completed"], 2)

    def test_placements_read_only_deduplicated_and_zero_entries(self):
        with self.assertRaises(sqlite3.OperationalError):
            placements(self.panel,state=self.state)
        self.assertFalse(self.state.exists())
        self.assertFalse(placements(self.panel)["intervals"][0])
        self.supply("Y")
        self.go()
        before = self.state.read_bytes()
        result = placements(self.panel,state=self.state)
        self.assertEqual(self.state.read_bytes(),before)
        self.assertEqual(result["summary"][0][0]["with_extension"],2)
        self.assertEqual(result["summary"][0][0]["open_requests"],1)
        self.assertEqual(len(result["intervals"][0]),1)
        self.assertEqual(result["participants"][0][0], dict(participant="N",entries=0,intervals=0))
        with self.assertRaises(ValueError):
            placements(Panel(example()+[person("A",500)]),state=self.state)

    def test_changed_history_is_rejected(self):
        self.supply("Y")
        self.go()
        with closing(sqlite3.connect(self.state)) as db, db:
            db.execute("UPDATE tasks SET evidence = 'changed' WHERE evidence IS NOT NULL")
        for check in (self.go, lambda: placements(self.panel,state=self.state)):
            with self.assertRaisesRegex(ValueError, "Modified evidence"):
                check()

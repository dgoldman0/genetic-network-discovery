"""Matched reassignment retains the search rules and never changes the register."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from genetic_network.continuity import blocks_from, calibrate
from genetic_network.journal import snapshot
from genetic_network.model import Panel
from genetic_network.workflow import run
from tests.test_engine import example, person, response


class ContinuityTest(unittest.TestCase):
    def setUp(self):
        self.panel=Panel(example()+[person("W",1000)])
        self.groups=[["X","W"]]

    def test_control_uses_confirmed_intervals(self):
        with TemporaryDirectory() as tmp:
            db=Path(tmp)/"state.sqlite"
            first,=run(self.panel,state=db)["queue"][0]
            run(self.panel,state=db,returns=[response(first)])
            before=db.read_bytes()
            result=calibrate(self.panel,self.groups,state=db,draws=999,minima=[4,7,8])
            self.assertEqual([r["participants"] for r in result["sensitivity"][0]],[2,2,0])
            self.assertTrue(.85<float(result["sensitivity"][0][0]["expected"])<1.15)
            self.assertEqual(result["summary"][0][0]["movable_entries"],1)
            self.assertEqual(result["participants"][0][0],dict(participant="N",longest_cm="0"))
            self.assertEqual(db.read_bytes(),before)
            self.assertEqual(len(snapshot(db,self.panel)[0]),1)
            self.assertEqual(calibrate(self.panel,self.groups,state=db,draws=999,minima=[4,7,8]),result)

    def test_invalid_comparison(self):
        for groups in ([],[["W"]],[["X","X"]],[["X"],["R"]],[["X","unknown"]]):
            with self.assertRaises(ValueError):
                calibrate(self.panel,groups)
        for edits in (dict(draws=0),dict(minima=[3]),dict(minima=[])):
            with self.assertRaises(ValueError):
                calibrate(self.panel,self.groups,**edits)
        with TemporaryDirectory() as tmp:
            path=Path(tmp)/"groups.tsv"
            path.write_text("wrong\theader\n")
            with self.assertRaises(ValueError):
                blocks_from(path)

    def test_complete_blocks_and_fixed_entries(self):
        panel=Panel(example()+[dict(kind="link",a="X",b="Y",span=[1,110,200,11,23],ref="fixture")])
        result=calibrate(panel,[["X"]],draws=1,minima=[4])
        self.assertEqual(result["summary"][0][0]["movable_entries"],0)
        self.assertEqual(result["sensitivity"][0][0]["upper_tail"],"1.0000")
        self.assertEqual(result["sensitivity"][0][0]["p025"],2)

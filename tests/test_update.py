"""Regression controls for the retrospective release and outstanding work."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from applications.jewish.update.build import original
from applications.jewish.update.evidence import EVIDENCE, OUT, load, short_tract
from applications.jewish.update.handoff import carry
from genetic_network.journal import snapshot
from genetic_network.model import Panel
from genetic_network.review import tract
from genetic_network.workflow import run


class NetworkUpdate(unittest.TestCase):
    def test_short_reader_never_changes_live_protocol(self):
        c = dict(in_n=100,in_tv=10,in_diff=8,in_diff_tv=0,
                 out_n=1000,out_tv=100,out_diff=100,out_diff_tv=10)
        row = dict(segment="fixed", span=[1,100,200,"0","6"], check=c, audit=c)
        self.assertEqual(short_tract(row,"GRCh37")[1:], ("pass","pass"))
        self.assertEqual(short_tract(dict(row, audit=dict(c,in_tv=5)),"GRCh37")[2], "sparse")
        self.assertEqual(short_tract(dict(row, audit=dict(c,in_diff=9)),"GRCh37")[2], "fail")
        with self.assertRaises(ValueError):
            tract(row,"GRCh37")
        for span in ([1,100,200,"0","5.999"], [1,100,200,"0","12"],
                     [6,24999999,25000000,"0","7"], [8,12999999,15000000,"0","7"]):
            with self.assertRaises(ValueError):
                short_tract(dict(row,span=span),"GRCh37")

    def test_handoff_stops_on_changed_history(self):
        old, _ = original()
        new = Panel.read(OUT/"panel.jsonl")
        with TemporaryDirectory() as tmp:
            a, b = Path(tmp)/"prior.sqlite", Path(tmp)/"successor.sqlite"
            run(old, state=a)
            before = a.read_bytes()
            carry(old,new,a,b)
            with self.assertRaises(ValueError):
                carry(old,new,a,a)
            with self.assertRaises(ValueError):
                snapshot(a,new)
            run(new,state=b,limit=7)
            with self.assertRaises(ValueError):
                carry(old,new,a,b)
            self.assertEqual(len(snapshot(b,new)[0]),7)
            self.assertEqual(before,a.read_bytes())
            run(old,state=a,limit=7)
            with self.assertRaises(ValueError):
                carry(old,new,a,b)

    def test_recheck_manifest(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/"manifest.tsv").write_bytes((EVIDENCE/"manifest.tsv").read_bytes())
            (root/"people.tsv").write_bytes(b"changed")
            with self.assertRaises(ValueError):
                load(root)

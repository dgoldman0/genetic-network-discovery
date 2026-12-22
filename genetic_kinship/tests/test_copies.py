"""Synthetic observations test local assignment scores independently of panel searches."""
import csv
from importlib.util import find_spec
from itertools import combinations
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from genetic_kinship import compare_copies
from genetic_kinship.copies import coefficients, PAIR, TRIPLE, FAMILY


def data(n=4):
    return dict(chrom=np.ones(8, int), cm=np.arange(8, dtype=float), bp=100+np.arange(8)*10,
                zeros=np.full(8, 7), ones=np.full(8, 7), tv=np.arange(8)%2==1,
                calls=np.zeros((8,n), np.uint8))


class Scores(unittest.TestCase):
    def test_normalization(self):
        for states, count in ((PAIR,2),(TRIPLE,9),(FAMILY,45)):
            self.assertEqual(len(set(states)), count)
            n = len(states[0])
            for f in (.01,.15,.5,.97):
                powers = [f**i*(1-f)**j for i in range(n+1) for j in range(n+1)]
                probs = coefficients(states) @ powers
                np.testing.assert_allclose(probs.sum(axis=0), 1., atol=1e-13)
                self.assertTrue((probs > 0).all())

    def test_pair_ratios_and_eligibility(self):
        d = data(2)
        d["calls"][0,1] = 1
        d["calls"][2,0] = 2
        d["ones"][4] = 1
        out = compare_copies(d, [(1,0,6)])
        ts, tv = [r for r in out["checks"][0] if r["omit"]==0]
        self.assertEqual(ts["observed"], 1)
        self.assertAlmostEqual(ts["difference"], np.log(.75))
        self.assertEqual(tv["observed"], 3)
        self.assertAlmostEqual(tv["difference"], 3*np.log(1.25))
        self.assertEqual((tv["first_bp"],tv["last_bp"],tv["gap_bp"]),(110,150,20))

    def test_missing_markers_omissions_and_gap_sides(self):
        d = data()
        d["calls"][1,3] = 2
        out = compare_copies(d, [(1,0,8)], parent_child=True, split_bp=120)
        family = [r for r in out["checks"][0] if r["comparison"]=="parent_child"]
        self.assertEqual([r["observed"] for r in family], [4,3,3,3,3,3,3,2,2,2])
        sides = [r for r in out["flanks"][0] if r["comparison"]=="parent_child"]
        self.assertEqual([r["observed"] for r in sides], [2,2,0,3])
        self.assertEqual(sides[2]["difference"],"NA")
        self.assertEqual((sides[0]["gap_left_bp"],sides[0]["gap_right_bp"]), (100,120))
        self.assertEqual(sum(r["comparison"]=="parent_child" for r in out["assignments"][0]),90)
        triple = [r for r in out["checks"][0] if r["columns"]=="1,2,3" and not r["omit"]]
        self.assertEqual([r["observed"] for r in triple],[4,4])
        empty = compare_copies(d,[(2,0,8)])
        self.assertFalse(empty["assignments"][0])
        self.assertTrue(all(r["difference"]=="NA" for r in empty["checks"][0]))

    def test_invalid_windows_and_roles(self):
        for window in ((1,0,0),(0,1,2),(1,0,np.inf),(1,np.nan,2)):
            with self.assertRaises(ValueError):
                compare_copies(data(), [window])
        with self.assertRaises(ValueError):
            compare_copies(data(3),[(1,0,4)],parent_child=True)
        with self.assertRaises(ValueError):
            compare_copies(data(),[(1,0,4),(1,4,8)],split_bp=100)
        with self.assertRaises(ValueError):
            compare_copies(data(5),[(1,0,4)])
        d = data()
        del d["bp"]
        with self.assertRaises(ValueError):
            compare_copies(d,[(1,0,4)])


@unittest.skipUnless(find_spec("genetic_network") and find_spec("genetic_network.loci"),
                     "Install Discovery with locus search for the inventory adapter")
class Inventory(unittest.TestCase):
    def test_inventory_to_marker_checks(self):
        from genetic_network.model import Panel, encode
        from genetic_network.loci import report
        from genetic_network.workflow import export
        records = [dict(kind="panel", name="demo", build="test", schema=1, min_cm=2)]
        ids = list("ABCD")
        for person in ids:
            records.append(dict(kind="person", id=person, mean_ce=1, assay=person, root=False,
                                reserved=False, date="1 CE", review="ok"))
        for a,b in combinations(ids,2):
            records.append(dict(kind="link", a=a, b=b, ref=a+b, span=[1,120,150,1,7]))
        panel = Panel(records)
        arm = dict(kind="arm", release=panel.digest, source="demo", a="A", b="B",
                   evidence="parent_child", markers=None, detection=None, copy="unknown", parent="A")
        tables = report(panel, records=[arm])
        key, = [r["locus"] for r in tables["loci"][0] if r["size"]==4]
        with TemporaryDirectory() as work:
            root = Path(work)
            folder, output = root/"inventory", root/"out"
            export(tables,folder)
            path, evidence, obs = root/"panel", root/"arms", root/"data.npz"
            path.write_text("".join(encode(r)+"\n" for r in records))
            evidence.write_text(encode(arm)+"\n")
            def invoke(*extra, **changes):
                values = dict(release=panel.digest, people=ids, assays=ids, marker_stage="unspaced",**data())
                np.savez(obs, **(values | changes))
                return subprocess.run([sys.executable,"-B","-m","genetic_kinship","copies",path,
                                       "--people",*ids,"--evidence",evidence,"--parent-child",
                                       "--observations",obs,"--out",output,*extra],
                                      capture_output=True,text=True)
            choose = ("--locus",folder,key)
            for change in (dict(release="wrong"),dict(assays=ids[::-1]),dict(people=ids[::-1]),
                           dict(marker_stage="spaced")):
                self.assertNotEqual(invoke(*choose,**change).returncode,0)
            evidence.write_text(encode(dict(arm,parent="B"))+"\n")
            self.assertIn("recorded parent",invoke("--window","1","0","6").stderr)
            hold = dict(arm,a="B",b="D",evidence="hold",parent="unknown")
            evidence.write_text(encode(arm)+"\n"+encode(hold)+"\n")
            self.assertIn("Identity hold",invoke(*choose).stderr)
            evidence.write_text(encode(dict(arm,source="changed"))+"\n")
            self.assertIn("pedigree evidence",invoke(*choose).stderr)
            evidence.write_text(encode(arm)+"\n")
            self.assertNotEqual(invoke("--locus",folder,"other").returncode,0)
            self.assertFalse(output.exists())
            result = invoke(*choose,"--split-bp","135")
            self.assertEqual(result.returncode,0,result.stderr)
            with (output/"checks.tsv").open() as f:
                rows = list(csv.DictReader(f,delimiter="\t"))
            self.assertEqual({r["observed"] for r in rows if r["omit"]=="0"},{"2"})
            self.assertTrue((output/"flanks.tsv").is_file())
            self.assertNotEqual(invoke(*choose).returncode,0)

"""The bridge search must retain uncertainty even for an apparent parent-child chain."""
import unittest
from tempfile import TemporaryDirectory
from pathlib import Path
import subprocess
import sys

from genetic_network.model import Panel, encode
from genetic_network.pedigrees.search import Layer, report
from genetic_network.pedigrees.families import extract_directed_pedigrees, families, Family
from genetic_network.pedigrees.groups import connected_components


def fixture():
    rows = [dict(kind="panel",name="fixture",schema=1,build="test",min_cm=4)]
    for person in "ABCDER":
        rows.append(dict(id=person,assay=person,date="test",review="ok",kind="person",
                         mean_ce=1000,reserved=person=="R",root=person=="A"))
    for i, (x,y) in enumerate(("AB","BC","AC","AR","CR")):
        rows.append(dict(a=x,b=y,kind="link",ref=str(i),span=[1,100,200,i,10+i]))
    return rows


class PedigreeTest(unittest.TestCase):
    def setUp(self):
        self.panel = Panel(fixture())

    def evidence(self, a,b,kind="parent_child",parent="unknown"):
        return dict(a=a,b=b,kind="arm",release=self.panel.digest,evidence=kind,
                    parent=parent,markers=None,detection=None,copy="unknown",source="fixture")

    def test_both_directions(self):
        before = list(self.panel.links)
        self.assertEqual(list(Layer(self.panel).rank(via="B")), [])
        layer = Layer(self.panel,[self.evidence("D","A","lead")],hide=[("C","A")])
        rows = list(layer.rank(between=("A","C")))
        self.assertEqual([r["b"] for r in rows],list("BDE"))
        self.assertEqual(rows[0]["left"],"0")
        self.assertEqual(rows[1]["known"],1)
        self.assertEqual(rows[2]["next"],"check_AB_BC")
        self.assertEqual(len(list(layer.rank(via="B"))),1)
        self.assertEqual(before,self.panel.links)

    def test_ties_and_holds(self):
        rows = list(Layer(self.panel).rank(between=("C","A")))
        self.assertEqual([r["rank"] for r in rows],[1,2,2])
        layer = Layer(self.panel,[self.evidence("A","B","hold")],hide=[("A","B")])
        self.assertEqual(len(list(layer.rank(between=("A","C")))),2)
        with self.assertRaises(ValueError):
            list(layer.rank(between=("A","B")))

    def test_undirected_is_insufficient(self):
        ab,bc = self.evidence("A","B"),self.evidence("C","B")
        def possible():
            data = report(self.panel,trio="ABC",records=[ab,bc],hide=[("A","C")])
            return {r["degree_ac"] for r in data["models"][0] if r["feasible"]}
        self.assertEqual(possible(), {0,1,2})
        ab["parent"],bc["parent"] = "A","B"
        self.assertEqual(possible(), {2})
        bc["parent"] = "C"
        self.assertEqual(possible(), {0})

    def test_dates_and_unsampled(self):
        samples = {f.name:f for f in families()}
        self.assertEqual(len(samples),70)
        f = samples["descent_3_3"]
        self.assertEqual(f.degrees(), (3,3,6))
        self.assertTrue(f.feasible({"A":(0,0),"C":(250,250)}))
        self.assertFalse(f.feasible({"A":(0,0),"C":(361,361)}))
        self.assertFalse(f.feasible({"A":(0,0),"B":(25,25),"C":(250,250)}))
        self.assertEqual(samples["parent_siblings"].degrees(),(1,1,1))
        with self.assertRaises(ValueError):
            Family("loop",(("A","B"),("B","A"))).parents()

    def test_guards(self):
        r = self.evidence("A","B")
        for record in (dict(r,release="old"),dict(r,b="R"),dict(r,detection=2),
                       dict(r,evidence="inferred"),dict(r,parent="C")):
            with self.assertRaises(ValueError):
                Layer(self.panel,[record])
        with self.assertRaises(ValueError):
            Layer(self.panel,[r,r])
        with self.assertRaises(ValueError):
            report(self.panel,between="AA")

    def test_cli(self):
        with TemporaryDirectory() as folder:
            path = Path(folder)/"panel.jsonl"
            path.write_text("".join(encode(r)+"\n" for r in fixture()))
            out = Path(folder)/"tables"
            command = [sys.executable,"-B","-m","genetic_network.pedigrees",str(path),
                       "--between","A","C","--out",str(out)]
            subprocess.run(command,check=True,capture_output=True)
            self.assertEqual(len((out/"candidates.tsv").read_text().splitlines()),4)
            self.assertNotEqual(subprocess.run(command,capture_output=True).returncode,0)

    def test_connected_components_and_directed_pedigrees(self):
        comps = connected_components([("B", "A"), ("C", "B"), ("E", "D")], nodes=("F",))
        self.assertEqual(comps, {"A": "A", "B": "A", "C": "A", "D": "D", "E": "D", "F": "F"})

        ped = extract_directed_pedigrees(
            parent_child=[("GG", "G"), ("G", "P1"), ("P1", "C1"), ("P2", "C1"), ("P1", "C2"), ("P2", "C2")],
            full_siblings=[("C2", "C1")],
        )
        self.assertEqual(ped.cyclic_nodes, ())
        self.assertEqual(ped.multi_parent_children, {})
        self.assertEqual(ped.trios, (("P1", "P2", "C1"), ("P1", "P2", "C2")))
        self.assertEqual(ped.full_siblings, (("C1", "C2"),))
        self.assertEqual(ped.chains_3gen, (("G", "P1", "C1"), ("G", "P1", "C2"), ("GG", "G", "P1")))
        self.assertEqual(ped.chains_4gen, (("GG", "G", "P1", "C1"), ("GG", "G", "P1", "C2")))

        inferred = extract_directed_pedigrees(
            parent_child=[("P1", "C1"), ("P2", "C1"), ("P1", "C2"), ("P2", "C2")],
            infer_siblings_from_trios=True,
        )
        self.assertEqual(inferred.full_siblings, (("C1", "C2"),))

        bad = extract_directed_pedigrees([("X", "Y"), ("Y", "X"), ("A", "K"), ("B", "K"), ("C", "K")])
        self.assertEqual(bad.cyclic_nodes, ("X", "Y"))
        self.assertEqual(bad.multi_parent_children, {"K": ("A", "B", "C")})

"""Exhaustive small calendars and graph controls for the dated search."""
from fractions import Fraction
from itertools import product
import unittest

from genetic_network.chronology import (Birth, calendar, calendar_bounds, chain_mass,
    family_mass, forward, kin, lag_likelihood, mass, pair_dates, parent)
from genetic_network.model import Panel
from genetic_network.pedigrees.chains import report, disjoint
from genetic_network.pedigrees.families import families
from genetic_network.pedigrees.groups import compare, rectangle
from genetic_network.pedigrees.search import Layer
from genetic_network.reconsider import pair


def panel(edges, people="ABCDEFGH", sources=None):
    rows = [dict(kind="panel",schema=1,name="calendar",min_cm=4,build="test")]
    for x in people:
        rows.append(dict(kind="person",id=x,date="1200-1250 CE",mean_ce=1225,
                         assay=x,review="test",root=x=="A",reserved=x=="R"))
    for i,(a,b) in enumerate(edges.split()):
        rows.append(dict(kind="link",a=a,b=b,span=[1,10,100,i,10+i],ref=str(i),
                         network=sources[i] if sources else "test"))
    return Panel(rows)


def observation(p, x, year):
    return dict(kind="birth",release=p.digest,source="example",person=x,early=year,late=year)


class CalendarTests(unittest.TestCase):
    def test_bounds_and_age(self):
        self.assertEqual(calendar_bounds("600-650 BCE"), (-650,-600))
        self.assertEqual(calendar_bounds("8 calBCE - 15 calCE"), (-8,15))
        self.assertIsNone(calendar_bounds("200 BP"))
        self.assertEqual(Birth.observed(102,104,2,3).weights, (1,2,2,1))
        p = {"A":dict(date="900 CE",mean_ce=901),"B":dict(date="undated")}
        t,a = calendar(p)
        self.assertEqual([a[x][0] for x in p], ["hold","unknown"])
        self.assertEqual(pair_dates(*t.values())["kin"],"NA")
        r = dict(release="id",person="A",kind="burial",early=900,late=900,
                 age_min=30,age_max=32,source="example")
        with self.assertRaises(ValueError):
            calendar(p, dates=[r],release="other")
        with self.assertRaises(ValueError):
            calendar(p,dates=[r,r],release="id")
        self.assertEqual(calendar(p,dates=[r],release="id")[0]["A"],Birth(868,1,3))

    def test_reviewed_bounds_keep_calendar_units_and_identity_checks(self):
        from genetic_network.chronology import date_intervals
        p = panel("AB BC")
        records = [observation(p, x, year) for x, year in zip("ABC", [1200, 1220, 1240])]
        change = dict(person="C", release=p.digest, source="revised", kind="burial",
                      early=-950, late=-900, age_min=10, age_max=20)
        hold = dict(change, person="B", kind="hold")
        birth = dict(change, person="A", kind="birth", age_min=0, age_max=0)
        layer = Layer(p, records)
        def bounds(kind):
            return date_intervals(p.people, layer.births, [change, hold, birth], p.digest, kind)
        self.assertEqual(bounds("birth")["C"], (-970, -910))
        self.assertEqual(bounds("burial")["C"], (-950, -900))
        self.assertNotIn("A", bounds("burial"))
        self.assertNotIn("B", bounds("birth"))
        self.assertNotIn("B", bounds("burial"))
        original = layer.inspect("ABC")[1]
        updated = layer.inspect("ABC", dates=[change])[1]
        self.assertTrue(any(r["feasible"] for r in original))
        self.assertEqual({r["model"] for r in updated if r["feasible"]},
                         {"unrelated", "onlyAB_1", "siblingsAB"})
        self.assertEqual(layer.inspect("ABC")[1], original)
        with self.assertRaisesRegex(ValueError, "Different calendar"):
            layer.inspect("ABC", dates=[dict(change, release="other")])
        blocked = dict(kind="arm", evidence="hold", release=p.digest, source="test", a="A", b="C",
                       parent="unknown", copy="unknown", markers=None, detection=None)
        with self.assertRaisesRegex(ValueError, "Identity hold"):
            Layer(p, records+[blocked]).inspect("ABC", dates=[change])

    def test_conditional_calendar(self):
        a,b = Birth(0,1),Birth(0,61)
        self.assertEqual(chain_mass((a,b),(forward(),)), Fraction(49,61))
        self.assertEqual(chain_mass((a,b),(parent("unknown"),)), Fraction(49,61))
        self.assertEqual(chain_mass((b,a),(parent("unknown"),)), Fraction(49,61))
        self.assertEqual(chain_mass((a,Birth(180,1)),(forward(3),)),1)
        self.assertEqual(chain_mass((a,Birth(181,1)),(forward(3),)),0)
        self.assertAlmostEqual(lag_likelihood(Fraction(49,61),(forward(),)), -4.110873864,8)
        # A-B and B-C each fit at some year but cannot use the same B year.
        c = Birth(121,1)
        b = Birth(60,2)
        self.assertEqual(chain_mass((a,b),(forward(),)),Fraction(1,2))
        self.assertEqual(chain_mass((b,c),(forward(),)),Fraction(1,2))
        self.assertEqual(chain_mass((a,b,c),(forward(),forward())),0)
        with self.assertRaises(ValueError):
            mass(dict(A=a,B=b,C=c),[("A","B",kin())]*2)

    def test_all_templates(self):
        years = {"A":Birth(0,2,2),"B":Birth(47,3),"C":Birth(59,3)}
        for f in families():
            weights = [list(t.first+j for j,n in enumerate(t.weights) for _ in range(n))
                       for t in years.values()]
            outcomes = [f.feasible({x:(y,y) for x,y in zip("ABC",ys)}) for ys in product(*weights)]
            self.assertEqual(family_mass(f,years),Fraction(sum(outcomes),len(outcomes)),f.name)


class NetworkTests(unittest.TestCase):
    def test_paths(self):
        p = panel("AB BC CD AE EF FD AD AR RD",people="ABCDEFR")
        def run(n):
            return report(p,hide=[("A","D")],endpoints=("A","D"),maximum=n)
        self.assertEqual(run(1)["candidates"][0],[])
        row, = run(2)["candidates"][0]
        self.assertEqual((row["disjoint"],row["shortest_paths"],row["continuous_cm"]),(1,2,"8"))
        self.assertFalse(disjoint(["ABCD","ABED"]))
        self.assertEqual(run(None)["candidates"][0],[row])
        with self.assertRaises(ValueError):
            run(0)
        with self.assertRaises(ValueError):
            report(p,endpoints=("A","D"))
        p = panel("AB BC CD DE")
        self.assertFalse(report(p,endpoints="AE")["candidates"][0])
        self.assertTrue(report(p,endpoints="AE",maximum=3)["candidates"][0])

    def test_maps_holds_leads(self):
        p = panel("AB BC",sources=["a","b"])
        r, = report(p)["candidates"][0]
        self.assertEqual(r["continuous_cm"],"0")
        # Distinct source networks sharing the same explicit map_id intersect continuously.
        same_map_rows = [dict(kind="panel",schema=1,name="calendar",min_cm=4,build="test")]
        for x in "ABC":
            same_map_rows.append(dict(kind="person",id=x,date="1200-1250 CE",mean_ce=1225,
                                      assay=x,review="test",root=x=="A",reserved=False))
        same_map_rows.append(dict(kind="link",a="A",b="B",span=[1,10,100,0,10],ref="0",
                                  network="panel_a",map_id="grch37_1240k_std"))
        same_map_rows.append(dict(kind="link",a="B",b="C",span=[1,10,100,1,11],ref="1",
                                  network="evidence_b",map_id="grch37_1240k_std"))
        r_same, = report(Panel(same_map_rows))["candidates"][0]
        self.assertEqual(r_same["continuous_cm"],"9")
        diff_map_rows = list(same_map_rows)
        diff_map_rows[-1] = dict(diff_map_rows[-1], network="panel_a", map_id="grch37_pacific_offset")
        r_diff, = report(Panel(diff_map_rows))["candidates"][0]
        self.assertEqual(r_diff["continuous_cm"],"0")
        def arm(a,b,k):
            return dict(kind="arm",a=a,b=b,release=p.digest,evidence=k,markers=None,
                        parent="unknown",copy="unknown",source="source",detection=None)
        self.assertFalse(report(p,records=[arm("A","C","hold")])["candidates"][0])
        row, = report(p,records=[arm("C","D","lead")],endpoints="AD")["candidates"][0]
        self.assertEqual(row["weakest"],1)
        self.assertFalse(report(p,records=[arm("C","D","lead"),arm("A","C","hold")],
                                endpoints="AD")["candidates"][0])

    def test_chronology_keeps_original_rank(self):
        p = panel("AB BC DE EF")
        records = [observation(p,x,y) for x,y in zip("ABCDEF",[0,500,0,100,130,110])]
        rows = report(p,records=records)["candidates"][0]
        self.assertEqual([(r["evidence_rank"],r["rank"],r["joint_mass"]) for r in rows],
                         [(1,1,1.),(1,2,0.)])
        self.assertEqual(rows[1]["endpoint_mass"],1.)

    def test_family_match(self):
        p = panel("AB CD EF GH BC")
        layer = Layer(p,hide=[("B","C")])
        times,_ = calendar(p.people)
        scores = {pair(x,y):float(x=="B" and y=="C") for x,y in product("AB","CDEFGH")}
        cov = {x:dict(family="1" if x in "EFGH" else x,stratum="s",markers=400) for x in p.people}
        rows, peers, members = compare(layer,times,"BC",{"all":scores},cov)
        r, = rows
        self.assertEqual((r["maximum"],r["mean_without_max"],r["mean_without_people"]),(1,0,0))
        self.assertEqual((len(members),len(peers),r["maximum_rank"],r["mean_without_max_rank"]),(4,1,1,2))
        self.assertEqual(rectangle("A","C",scores)["mean_without_max"],"NA")
        with self.assertRaises(ValueError):
            compare(Layer(p),times,"BC",{"all":scores})
        with self.assertRaises(ValueError):
            compare(layer,times,"BC",{"all":{}})

"""Synthetic reviews, graph enumeration and snapshot isolation for chain search."""
import copy
import csv
from itertools import combinations, permutations, pairwise, product
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from genetic_network.journal import snapshot
from genetic_network.model import Panel, decode, encode
from genetic_network.pedigrees.chains import report, shortest
from genetic_network.pedigrees.search import Layer
from genetic_network.pedigrees.validation import POLICY, fingerprint
from genetic_network.reconsider import pair
from genetic_network.workflow import run
from tests.test_chronology import observation, panel
from tests.test_engine import example, response


def arm(p, ab, evidence):
    return dict(kind="arm", release=p.digest, source="family", a=ab[0], b=ab[1], evidence=evidence,
                markers=None, detection=None, copy="unknown", parent="unknown")


def assessment(layer, k, grade):
    a, b = k
    item = dict(kind="pair", a=a, b=b, arm=layer.evidence.get(k, {}).get("source"),
                links=sorted(l.ref for l in layer.links.get(k, ())), sources=[["study", a+b]],
                status="retained", checks=[], review=None)
    if layer.held(k) or grade is None:
        item["status"] = "held" if layer.held(k) else "unassessed"
        return item
    tests = ["screen", "replay", "markers", "chromosomes", "diploid", "replication"][:[0,2,4,5,6][grade]]
    for name in tests:
        libs = [["A2"], ["B2"]] if name == "replication" else [["A1"], ["B1"]]
        item["checks"].append(dict(id=name, scope="pair", test=name, source=["study",name],
                                   protocol="method", version="1", outcome="pass", detail="fixture",
                                   depends=[] if name == "screen" else ["screen"], libraries=libs))
    item["review"] = dict(reason="synthetic", source=["study","decision"], primary="screen" if tests else None,
                          used=tests[1:], required=tests[2:4],
                          independent="replication" if grade == 4 else None, supersedes=None)
    return item


def companion(p, tiers, records=(), state=None):
    layer = Layer(p, records, state)
    decisions = snapshot(state, p)[1]
    header = dict(kind="validation", schema=1, policy=POLICY, release=p.digest,
                  evidence_sha256=fingerprint(records),
                  state_sha256=None if state is None else fingerprint(
                      [[k,d.evidence] for k,d in sorted(decisions.items())]),
                  artifacts={"study":dict(revision="rev", sha256="a"*64)})
    return [header] + [assessment(layer, k, tiers.get("".join(k))) for k in sorted(layer.observed)]


class ValidationTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.folder = Path(temp.name)
        self.val = self.folder/"checks.jsonl"
        self.p = panel("AB BD AC CE ED", people="ABCDE")
        self.tiers = dict(AB=3, BD=1, AC=2, CE=2, DE=2)

    def save(self, rows):
        self.val.write_text("".join(encode(r)+"\n" for r in rows))
        return self.val

    def test_filter_before_search(self):
        self.save(companion(self.p, self.tiers))
        def search(minimum=None, **args):
            return report(self.p, validation=self.val, min_validation=minimum, endpoints=["A","D"], **args)
        before, = search()["candidates"][0]
        self.assertEqual((before["best_path"],before["weakest_validation"]), ('["A","B","D"]',"V1"))
        after, = search("V2")["candidates"][0]
        self.assertEqual((after["best_path"],after["weakest_validation"]), ('["A","C","E","D"]',"V2"))
        self.assertFalse(search("V2", maximum=1)["paths"][0])
        empty = search("V4")
        self.assertFalse(empty["paths"][0])
        stats = empty["summary"][0][0]
        self.assertEqual((stats["eligible_pairs"],stats["components"],stats["isolates"]),(0,5,5))
        self.assertEqual(decode(stats["excluded"]), {"V1":1,"V2":3,"V3":1})

    def test_registered_comparison_does_not_reopen(self):
        for p, records in ((self.p,[arm(self.p,"AD","lead")]), (panel("AB BD AD"), [])):
            self.save(companion(p, dict(self.tiers, AD=1, BD=2), records))
            opts = dict(records=records, validation=self.val, min_validation="V2")
            self.assertFalse(any(r["a"]=="A" and r["b"]=="D" for r in report(p,**opts)["candidates"][0]))
            with self.assertRaisesRegex(ValueError,"Existing comparison"):
                report(p, endpoints="DA", **opts)
            restored = report(p, endpoints="DA", hide=["AD"], **opts)
            self.assertTrue(restored["candidates"][0])
            self.assertNotIn(("A","D"), {(r["a"],r["b"]) for r in restored["assessments"][0]})

    def test_holds_and_both_inputs(self):
        records = [arm(self.p,"BD","recorded"), arm(self.p,"AE","hold")]
        self.save(companion(self.p,self.tiers,records))
        result = report(self.p, records=records, validation=self.val, min_validation="V2",
                        endpoints="AD", hide=["AE"])
        self.assertFalse(result["paths"][0])
        with self.assertRaisesRegex(ValueError,"Identity hold"):
            report(self.p, records=records, validation=self.val, endpoints="AE", hide=["EA"])
        hidden = report(self.p, records=records, validation=self.val, endpoints="AD", hide=["BD"])
        self.assertFalse(hidden["paths"][0])

    def test_validation_breaks_ties_only_within_a_pair(self):
        p = panel("AB BD AC CD EF FG")
        original = report(p)["candidates"][0]

        def ranks(rows):
            return [(r["a"], r["b"], r["rank"], r["evidence_rank"]) for r in rows]

        self.assertEqual(original[0]["best_path"], '["A","B","D"]')
        for bd, ac, cutoff, winner, tier in [
            (1, 3, None, "C", "V3"),
            (1, 3, "V1", "C", "V3"),
            (None, 0, None, "C", "V0"),
            (1, 1, None, "B", "V1"),
            (None, None, None, "B", "NA"),
        ]:
            with self.subTest(bd=bd, ac=ac, cutoff=cutoff):
                self.save(companion(p, dict(AB=4, BD=bd, AC=ac, CD=ac, EF=2, FG=2)))
                result = report(p, validation=self.val, min_validation=cutoff)
                candidates = result["candidates"][0]
                self.assertEqual(ranks(candidates), ranks(original))
                best = candidates[0]
                self.assertEqual(decode(best["best_path"]), ["A", winner, "D"])
                self.assertEqual(best["weakest_validation"], tier)
                self.assertEqual(best["shortest_paths"], 2)
                self.assertEqual(result["paths"][0][0]["path"], best["best_path"])

    def test_evidence_overlap_and_dates_take_precedence_over_validation(self):
        p = panel("AB BD AC CD")
        for graph, records in [
            (p, [arm(p, "AB", "recorded"), arm(p, "BD", "recorded")]),
            (panel("AB BD AC CD", sources=["x", "x", "x", "y"]), []),
            (p, [observation(p, "C", 500)]),
        ]:
            self.save(companion(graph, dict(AB=1, BD=1, AC=3, CD=3), records))
            result = report(graph, records=records, endpoints="AD", validation=self.val)
            best, = result["candidates"][0]
            self.assertEqual((best["best_path"], best["weakest_validation"]), ('["A","B","D"]', "V1"))

    def test_annotations_and_prior_results(self):
        p = panel("AB BD AC CD",sources=["x","y","x","y"])
        data = companion(p,dict(AB=4, BD=4, AC=0))
        prior = dict(kind="prior",a="A",b="D",source=["study","prior"],test="other",outcome="no_hit")
        self.save(data+[prior])
        old = report(p, endpoints="AD")
        new = report(p, endpoints="AD", validation=self.val)
        for name in old:
            self.assertEqual(len(new[name][0]),len(old[name][0]))
            for a,b in zip(old[name][0],new[name][0]):
                self.assertLessEqual(a.items(), b.items())
        r, = new["candidates"][0]
        self.assertEqual((r["shortest_paths"],r["weakest_validation"],r["continuous_cm"]),(2,"V4","0"))
        self.assertEqual(decode(r["prior_results"]),[prior])
        self.assertEqual(decode(new["paths"][0][1]["validation"]),["V0","unassessed"])
        masked = report(p, endpoints="DA", validation=self.val, hide=["DA"])
        self.assertEqual(masked["candidates"][0][0]["prior_results"],"[]")
        strict = report(p, endpoints="AD", validation=self.val,min_validation="V0")
        self.assertEqual(strict["candidates"][0][0]["weakest_validation"],"V4")
        self.assertNotIn("assessments",old)
        self.assertNotIn("weakest_validation",old["paths"][0][0])

    def test_coverage_against_exhaustive_paths(self):
        edges = sorted(self.tiers)
        for bits in product([True,False], repeat=len(edges)):
            allowed = {k for k,active in zip(edges,bits) if active}
            self.save(companion(self.p,{k:0 for k in allowed}))
            layer = Layer(self.p,validation=self.val,min_validation="V0")
            expected = set()
            for a,b in combinations("ABCDE",2):
                if a+b in edges:
                    continue
                for n in range(1,4):
                    found = set()
                    for inside in permutations(sorted(layer.people-{a,b}),n):
                        path = (a,*inside,b)
                        if all("".join(pair(x,y)) in allowed for x,y in pairwise(path)):
                            found.add(path)
                    if found:
                        expected.update(found)
                        break
            for depth in (1,2,3):
                self.assertEqual(set(shortest(layer,depth)), {p for p in expected if len(p)<=depth+2})

    def test_cumulative_requirements(self):
        p = panel("AB")
        def grade(row):
            self.save([data[0],row])
            return report(p,validation=self.val)["assessments"][0][0]["tier"]
        data = companion(p,{"AB":4})
        self.assertEqual(grade(data[1]),"V4")
        for index, tier in ((1,"V0"),(2,"V1"),(3,"V1"),(4,"V2"),(5,"V3")):
            row = copy.deepcopy(data[1])
            row["checks"][index]["outcome"]="sparse"
            self.assertEqual(grade(row),tier)
        row = copy.deepcopy(data[1])
        row["checks"][3]["test"]="markers"
        self.assertEqual(grade(row),"V1")
        for status in ("review","rejected"):
            row["status"]=status
            self.assertEqual(grade(row),"NA")
            self.assertFalse(report(p,validation=self.val,min_validation="V0")["summary"][0][0]["eligible_pairs"])

    def test_refuse_unbound_or_conflicting_records(self):
        p = panel("AB")
        data = companion(p,{"AB":4})
        for edit in [
            lambda h,r: h.update(policy="future"),
            lambda h,r: h.update(release="x"),
            lambda h,r: h.update(evidence_sha256="x"),
            lambda h,r: r.update(a="B",b="A"),
            lambda h,r: r.update(status="held"),
            lambda h,r: r.update(tier="V4"),
            lambda h,r: r.update(links=[]),
            lambda h,r: r["checks"][-1].update(libraries=[["A1"],["B2"]]),
            lambda h,r: r["checks"][1].update(libraries=None),
            lambda h,r: r["checks"][4]["depends"].append("replication"),
            lambda h,r: r["checks"][1].update(scope="direction"),
            lambda h,r: r["checks"][0].update(depends=["replay"]),
            lambda h,r: r["checks"][2].update(depends=["missing"]),
            lambda h,r: r["checks"][3].update(source=["unknown","row"]),
            lambda h,r: r["checks"].append(r["checks"][1]),
            lambda h,r: r["review"].update(required=["unused"]),
            lambda h,r: r["review"].update(required=["diploid"]),
        ]:
            rows=copy.deepcopy(data)
            edit(*rows)
            with self.subTest(edit=edit), self.assertRaises(ValueError):
                report(p,validation=self.save(rows),hide=["AB"])
        for rows in [data[:1],data+data[1:],[]]:
            with self.assertRaises(ValueError):
                report(p,validation=self.save(rows))
        with self.assertRaises(ValueError):
            report(p,min_validation="V1")
        with self.assertRaises(ValueError):
            report(p,validation=self.save(data),records=[arm(p,"AB","recorded")])

    def test_interval_is_bound_and_cannot_promote_a_pair(self):
        p = panel("AB", sources=["map-A"])
        rows = companion(p, {"AB": 2})
        row = rows[1]
        raw = dict(row["checks"][1], id="fragment", test="raw", scope="interval",
                   link="0", map_id="map-A", span=[1, 10, 100, 0, 10])
        row["checks"].append(raw)
        item, = report(p, validation=self.save(rows))["assessments"][0]
        self.assertEqual(item["tier"], "V2")
        self.assertEqual(decode(item["review"]), row["review"])
        for update in (dict(map_id="map-B"), dict(link="absent"), dict(span=[1, 10, 99, 0, 10])):
            row["checks"][-1] = dict(raw, **update)
            with self.assertRaisesRegex(ValueError, "interval"):
                report(p, validation=self.save(rows))
        row["checks"][-1] = raw
        row["review"]["used"].append("fragment")
        with self.assertRaisesRegex(ValueError, "primary screen"):
            report(p, validation=self.save(rows))

    def test_read_only_snapshot(self):
        state = self.folder/"register.sqlite"
        p = Panel(example())
        first, = run(p,state=state)["queue"][0]
        second, = run(p,state=state,returns=[response(first)])["queue"][0]
        self.save(companion(p,{"XY":1},state=state))
        before = state.read_bytes()
        result = report(p,state=state,validation=self.val,min_validation="V2")
        self.assertEqual(result["summary"][0][0]["eligible_pairs"],0)
        self.assertEqual(before,state.read_bytes())
        run(p,state=state,returns=[response(second)])
        with self.assertRaisesRegex(ValueError,"Different validation"):
            report(p,state=state,validation=self.val)
        self.save(companion(p,{"XY":1,"YZ":2},state=state))
        self.assertFalse(report(p,state=state,validation=self.val,min_validation="V2")["candidates"][0])
        self.assertEqual(len(report(p,state=state,validation=self.val,min_validation="V1")["candidates"][0]),1)

    def test_cli_requires_an_explicit_bound_file(self):
        source=self.folder/"panel.jsonl"
        source.write_text("".join(encode(r)+"\n" for r in example()))
        self.save(companion(Panel.read(source),{}))
        out=self.folder/"out"
        for options in (["--chains","--min-validation","V1"],["--via","*","--validation",self.val],
                        ["--chains","--validation",self.val,"--min-validation","V1"]):
            r=subprocess.run([sys.executable,"-B","-m","genetic_network.pedigrees",source,
                              "--out",out,*options],capture_output=True)
            self.assertEqual(r.returncode,0 if len(options)==5 else 2,r.stderr)
            self.assertEqual(out.exists(),not r.returncode)
        with (out/"paths.tsv").open() as f:
            self.assertIn("weakest_validation",next(csv.reader(f,delimiter="\t")))

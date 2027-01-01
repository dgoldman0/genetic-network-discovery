"""An unoriented trio has the union of three ordered joint comparisons."""
from importlib.util import find_spec
from itertools import permutations
import json
import unittest

from genetic_kinship import fit_trio, fit_unordered_trio
from test_kinship import example


@unittest.skipUnless(find_spec("genetic_network"), "Optional Discovery menu")
class Unordered(unittest.TestCase):
    def test_unique_graphs_joint_scores_and_input_permutations(self):
        from genetic_network.pedigrees.families import families
        data = example()
        data["calls"][4, 0] = 2
        ids = ("a", "b", "c")
        rows, audit = fit_unordered_trio(data, ids)
        for mode in ("all", "tv"):
            group = [r for r in rows if r["markers"] == mode]
            self.assertEqual(len(group), 152)
            self.assertEqual(len({r["model"] for r in group}), 152)
            self.assertEqual(sum(r["centered"] for r in group), 123)
            self.assertEqual(sum(len(r["aliases"].split(",")) for r in group), 210)
            self.assertEqual(min(r["loss"] for r in group if r["best"]), 0.)
        lookup = {(r["markers"], k): r["log_ratio"] for r in rows
                  for k in r["aliases"].split(",")}
        for perm in permutations(range(3)):
            new = dict(data, calls=data["calls"][:, perm])
            names = tuple(ids[i] for i in perm)
            self.assertEqual(fit_unordered_trio(new, names), (rows, audit))
            order = "".join(names).upper()
            if order in ("ABC", "BAC", "ACB"):
                ordered, selected = fit_trio(new, families())
                self.assertEqual(selected, audit)
                for r in ordered:
                    if r["view"] == "joint":
                        self.assertAlmostEqual(lookup[r["markers"], order+"/"+r["model"]],
                                               r["log_ratio"], places=6)

    def test_empty_transversions_and_validation(self):
        data = example()
        data["tv"][:] = False
        for ids in ("ABC", ["a", "b", "a"], ["", "b", "c"], ["a", "c"]):
            with self.assertRaises(ValueError):
                fit_unordered_trio(data, ids)
        with self.assertRaises(ValueError):
            fit_unordered_trio(example(4), list("ABC"))
        rows, audit = fit_unordered_trio(data, list("ABC"))
        self.assertEqual(audit["tv_sites"], 0)
        self.assertTrue(all((r["log_ratio"], r["loss"], r["best"]) == ("NA", "NA", 0)
                            for r in rows if r["markers"] == "tv"))

    def test_all_three_roles_birth_constraints_and_holds(self):
        from genetic_kinship.network import unordered
        from genetic_network.model import Panel
        from tempfile import TemporaryDirectory
        from pathlib import Path
        records = [dict(kind="panel", schema=1, build="synthetic", name="test", min_cm=4)]
        records.extend(dict(kind="person", id=x, assay=x, date="unknown", mean_ce=1000,
                            review="test", root=False, reserved=False) for x in "ABC")
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"panel.jsonl"
            path.write_text("".join(json.dumps(r)+"\n" for r in records))
            panel = Panel.read(path)
        ids = list("BAC")
        meta = dict(observations_sha256="test", marker_stage="unspaced")
        arm = dict(kind="arm", release=panel.digest, a="A", b="C", evidence="parent_child",
                   markers=None, detection=None, copy="unknown", parent="C", source="test")
        birth = dict(kind="birth", person="C", early=900, late=905, release=panel.digest, source="test")
        tables = unordered(panel, [arm, birth, dict(birth, person="A", early=925, late=930)],
                           ids, example(), meta)
        feasible = {r["model"] for r in tables["models"][0] if r["feasible"]}
        change = dict(person="C", release=panel.digest, kind="burial", early=1200, late=1200,
                      age_min=10, age_max=20, source="new dating")
        revised = unordered(panel, [arm, birth, dict(birth, person="A", early=925, late=930)],
                            ids, example(), meta, dates=[change])
        self.assertEqual(tables["scores"], revised["scores"])
        self.assertEqual(revised["summary"][0][0]["feasible"], 0)
        self.assertIn("dates_sha256", revised["summary"][0][0])
        self.assertIn("ABC/onlyCA_1", feasible)
        self.assertNotIn("ABC/onlyAC_1", feasible)
        self.assertNotIn("ABC/separate_1_1", feasible)
        self.assertIn("ACB/branches_1_1", feasible)
        self.assertIn("BAC/reverse_1_1", feasible)
        for a, b in ("AB", "BC", "AC"):
            with self.assertRaisesRegex(ValueError, "Identity hold"):
                unordered(panel, [dict(arm, a=a, b=b, evidence="hold", parent="unknown")],
                          ids, example(), meta)

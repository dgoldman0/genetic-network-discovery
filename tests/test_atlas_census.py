"""Recount the public Atlas coverage tables without the panel or numerical packages."""
import csv
from pathlib import Path
import unittest


def rows(name):
    path = Path(__file__).resolve().parents[1] / "applications" / "atlas" / "outputs" / (name + ".tsv")
    with path.open() as stream:
        return [{k: int(v) if v.isdecimal() else v for k, v in r.items()}
                for r in csv.DictReader(stream, delimiter="\t")]


class AtlasCensus(unittest.TestCase):
    def test_coverage(self):
        records = rows("cases")
        self.assertEqual(len(records), 83 * 3)
        by_part = {p: {r["case"]: r for r in records if r["part"] == p}
                   for p in ("left", "center", "right")}
        center = by_part["center"]
        for part in by_part.values():
            self.assertEqual(set(part), set(range(83)))
            for i, r in part.items():
                for key in ("pilot", "cohort", "group"):
                    self.assertEqual(r[key], center[i][key])
                self.assertLessEqual(max(r["in_range"], r["repeated"]), r["below_one"] + r["one_to_five"])

        def sizes(r):
            variable = r["common"] + r["one_to_five"] + r["below_one"]
            return dict(pilot=r["common"], add_all_variable=variable, ceiling=variable+r["uniform"],
                        add_one_to_five=variable-r["below_one"], add_repeated=r["common"]+r["repeated"],
                        add_in_range=r["common"]+r["in_range"])

        def groups(ids):
            return {center[i]["group"] for i in ids}

        pilot = {i for i, r in center.items() if r["pilot"]}
        eligible = {}
        for r in rows("coverage"):
            rule = r["rule"]
            ids = set.intersection(*({i for i in part if sizes(part[i])[rule] >= 20}
                                     for part in by_part.values()))
            eligible[rule] = ids
            self.assertEqual(r["children"], len(ids))
            self.assertEqual(r["groups"], len(groups(ids)))
            self.assertEqual(r["outside"], sum(center[i]["cohort"] != "carpathian_migration" for i in ids))
            self.assertEqual(r["new_groups"], len(groups(ids) - groups(pilot)))
            self.assertEqual(r["additional"], len(ids - pilot))
            self.assertEqual(r["additional_in_old_groups"],
                             sum(center[i]["group"] in groups(pilot) for i in ids - pilot))
            self.assertEqual(r["central"], sum(sizes(t)[rule] for t in center.values()))
            self.assertEqual(r["eligible_central"], sum(sizes(center[i])[rule] for i in ids))
        self.assertEqual(eligible["pilot"], pilot)
        self.assertEqual(set(eligible), set(sizes(center[0])))
        variable = eligible["add_all_variable"]
        self.assertEqual((len(pilot), len(variable), len(eligible["ceiling"])), (49, 66, 75))
        subsets = dict(all=set(center), pilot=pilot, additional=variable-pilot, remaining=set(center)-variable)
        for r in rows("bands"):
            ids = subsets.pop(r.pop("scope"))
            self.assertEqual(r.pop("children"), len(ids))
            for k, count in r.items():
                self.assertEqual(count, sum(center[i][k] for i in ids))
        self.assertFalse(subsets)

    def test_reference(self):
        reference = rows("reference")
        self.assertEqual(sum(r["markers"] for r in reference), 6734)
        self.assertEqual(sum(r["holdouts"] for r in reference), 1237051)
        self.assertEqual(sum(float(r["disagreements"]) for r in reference), 437)
        for r in reference:
            self.assertEqual(r["markers"], r["common"] + r["one_to_five"] + r["below_one"]
                             + r["uniform"] + r["low_count"])
            self.assertAlmostEqual(float(r["contrast"]), 1 - float(r["within"]) / float(r["between"]))

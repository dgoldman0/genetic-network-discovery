"""Synthetic controls for lineage membership, provenance and family histories."""
from copy import deepcopy
from hashlib import sha256
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from genetic_network.journal import snapshot
from genetic_network.lineages import read, report
from genetic_network.lineages.evidence import Tree
from genetic_network.model import Panel, decode, encode
from genetic_network.placement import placements
from genetic_network.workflow import run
from tests.test_engine import example, response
from tests.test_pedigrees import fixture


def header(panel):
    return dict(kind="lineages", schema=1, release=panel.digest)


def tree(system="Y", **changes):
    return dict(dict(kind="tree", system=system, tree="synthetic", version="1",
                     parents={"root": None, "G": "root", "G1": "G", "K": "G", "G12": "root"},
                     aliases={"renamed": "G1"}, source="synthetic tree", source_sha256="f"*64),
                **changes)


def call(person, branch="G1", system="Y", **changes):
    return dict(dict(kind="observation", person=person, system=system, id=person+system,
                     branch=branch, tree="synthetic", version="1", source="synthetic archive",
                     source_sha256="a"*64, assay="test", support="supported", flags=[],
                     method="archive", resolution="reported node"), **changes)


def birth(panel, person, sex, year=None):
    return dict(kind="birth", release=panel.digest, person=person, sex=sex, source="synthetic",
                early=year if year is not None else 900, late=year if year is not None else 1100)


def arm(panel, a, b, kind="recorded", parent="unknown"):
    return dict(kind="arm", release=panel.digest, a=a, b=b, evidence=kind, parent=parent,
                markers=None, detection=None, copy="unknown", source="synthetic register")


def table(report, name):
    return report[name][0]


def by_target(report):
    return {row["b"]: row for row in table(report, "comparisons")}


class LineageSearchTest(unittest.TestCase):
    def setUp(self):
        self.panel = Panel(fixture())
        self.header = header(self.panel)

    def search(self, *rows, start="D", **options):
        return report(self.panel, [self.header, *rows], start=start, **options)

    def test_lookup_preserves_branch_qualifiers(self):
        reference = Tree(tree("mt", parents={"R": None, "R1": "R", "R1+5": "R1"},
                              aliases={"old": "R1+5"}))
        self.assertEqual(reference.path("R1+5"), ["R1+5", "R1", "R"])
        self.assertEqual(reference.path("old"), reference.path("R1+5"))
        self.assertEqual(reference.path("R1+6"), [])
        self.assertEqual(reference.path("R1(xR1+5)"), [])

    def test_isolated_people_in_either_system(self):
        for system in ("Y", "mt"):
            data = self.search(call("D", system=system), call("E", system=system))
            self.assertEqual(by_target(data)["E"]["state"], "same_label")
            self.assertEqual(table(data, "context"), [])
            self.assertEqual(table(data, "groups"), [dict(system=system, tree="", version="",
                             shared="G1", count=1, members='["E"]')])
            self.assertNotIn("models", data)
            self.assertNotIn("degree", encode(table(data, "comparisons")))
            self.assertIsNone(table(data, "people")[0]["earliest_birth"])

    def test_direct_only_even_with_coarse_intermediate(self):
        rows = [tree(), call("D"), call("A", "G"), call("B", "K"),
                call("C", "G12"), call("E", "renamed")]
        data = self.search(*rows)
        hits = by_target(data)
        self.assertEqual({p:r["state"] for p,r in hits.items()},
                         dict(A="descendant", B="conflict", C="conflict", E="same_branch"))
        self.assertEqual(hits["B"]["shared"], "G")
        self.assertEqual(hits["C"]["shared"], "root")  # G12 is not below G1
        self.assertEqual(hits["E"]["same_label"], 0)
        self.assertEqual([decode(g["members"]) for g in table(data, "groups")], [["A"], ["E"]])
        self.assertEqual(by_target(self.search(*rows, start="A"))["B"]["state"], "ancestor")
        self.assertEqual(by_target(self.search(*rows, labels_only=True))["E"]["state"],
                         "different_label")
        self.assertEqual(data, self.search(*reversed(rows)))

    def test_uncertainty_and_tree_versions(self):
        markers = dict(source="site table", source_sha256="7"*64, build="test", orientation="forward",
                       supporting="positive", conflicting="negative", missing="unread", callable="mask")
        data = self.search(tree(), call("D"), call("A", version="2"),
                           call("B", None, method="markers", support="uncertain", markers=markers),
                           call("C", "K", support="reported"), call("E", "K", flags=["low coverage"]))
        self.assertEqual({p:r["state"] for p,r in by_target(data).items()},
                         dict(A="incomparable", B="unresolved", C="unresolved", E="unresolved"))
        self.assertEqual(by_target(data)["A"]["same_label"], 1)
        self.assertEqual(decode(next(row["markers"] for row in table(data, "observations")
                                     if row["person"] == "B")), markers)
        self.assertEqual(table(data, "groups"), [])
        other = self.search(tree(), call("A", "unmapped"), call("D"))
        self.assertEqual(by_target(other)["A"]["state"], "unresolved")

    def test_conflicting_replicates_stay_visible(self):
        rows = [tree(), call("D"), call("A"), call("A", "K", id="repeat", assay="second")]
        data = self.search(*rows)
        self.assertEqual({r["state"] for r in table(data, "comparisons")}, {"same_branch", "conflict"})
        self.assertEqual({r["finding"] for r in table(data, "comparisons")}, {"review"})
        self.assertEqual(table(data, "groups"), [])
        self.assertEqual(table(data, "replicates")[0]["state"], "conflict")
        self.assertEqual(data, self.search(*reversed(rows)))
        self.assertEqual(table(self.search(*rows, start="A"), "groups"), [])

    def test_blank_archive_coexists_with_supplemental_call(self):
        blank = call("A", None, system="mt", tree=None, version=None, method="archive",
                     support="uncertain", id="A_arch")
        recovered = call("A", "G1", system="mt", method="markers", support="supported",
                         id="A_supp", source_sha256="b"*64)
        peer = call("D", "G1", system="mt", method="archive", support="reported")
        data = self.search(tree("mt"), peer, blank, recovered, system="mt")
        # Pairwise comparison uses recovered call cleanly without review; both observations remain visible
        self.assertEqual(len(table(data, "comparisons")), 1)
        self.assertEqual(by_target(data)["A"]["state"], "same_branch")
        self.assertEqual(by_target(data)["A"]["finding"], "compatible")
        self.assertEqual([decode(g["members"]) for g in table(data, "groups")], [["A"]])
        self.assertEqual(len(table(data, "observations")), 3)
        self.assertEqual(len(table(data, "replicates")), 1)
        self.assertEqual(table(data, "replicates")[0]["state"], "unresolved")
        # Searching starting from A also works cleanly
        from_a = self.search(tree("mt"), peer, blank, recovered, start="A", system="mt")
        self.assertEqual(by_target(from_a)["D"]["finding"], "compatible")
        # Flagged blank archive or uncertain marker replicate still forces review
        flagged_blank = dict(blank, flags=["PROVISIONAL_PASS"])
        data_flagged = self.search(tree("mt"), peer, flagged_blank, recovered, system="mt")
        self.assertEqual({r["finding"] for r in table(data_flagged, "comparisons")}, {"review"})
        uncertain_marker = dict(blank, method="markers", id="A_fail", source_sha256="c"*64)
        data_um = self.search(tree("mt"), peer, uncertain_marker, recovered, system="mt")
        self.assertEqual({r["finding"] for r in table(data_um, "comparisons")}, {"review"})
        # Conflicting second supplemental call alongside blank archive still forces review
        conflict = call("A", "K", system="mt", method="markers", support="supported",
                        id="A_supp2", source_sha256="d"*64)
        data_conf = self.search(tree("mt"), peer, blank, recovered, conflict, system="mt")
        self.assertEqual({r["finding"] for r in table(data_conf, "comparisons")}, {"review"})

    def test_bad_inputs(self):
        for bad in (tree(parents={"r":None, "x":"y", "y":"x"}), tree(parents={"r":"absent"}),
                    tree(parents={"x":None, "y":None}), tree(aliases={"G":"K"}),
                    tree(aliases={"bad":"missing"}), tree(parents={"r":None, "x":"other"}),
                    call("R"), call("unknown"), call("A", ".."), call("A", "n/a (female)"),
                    call("A", source_sha256="x"), call("A", "G", id="DY"), call("D", "K"),
                    call("A", system="X"), call("A", markers={"count": 5}), call("A", None),
                    call("A", version=None), call("A", flags=["one","one"]), call("A", count=15)):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                self.search(call("D"), bad)
        for bad in (dict(self.header, schema=True), dict(self.header, release="old")):
            with self.assertRaises(ValueError):
                report(self.panel, [bad, call("D")], start="D")
        with self.assertRaises(ValueError):
            self.search(tree(), tree(aliases={}), call("D"))
        with self.assertRaises(ValueError):
            self.search(call("D"), start="R")
        with self.assertRaises(ValueError):
            self.search(call("D"), system="mt")
        duplicate = Panel([dict(r, master_id="same") if r["kind"] == "person" else r for r in fixture()])
        with self.assertRaises(ValueError):
            report(duplicate, [header(duplicate), call("D"), call("E")], start="D")

    def test_reserved_alias_without_observations_still_blocks_identity(self):
        panel = Panel([dict(row, master_id="shared") if row.get("id") in ("D","R") else row
                       for row in fixture()])
        with self.assertRaisesRegex(ValueError, "duplicate"):
            report(panel, [header(panel), call("A"), call("D")], start="A")
        result = report(panel, [header(panel), call("A"), call("E")], start="A")
        self.assertEqual(list(by_target(result)), ["E"])

    def test_holds_and_masks_remove_every_pair_source(self):
        rows = [call(x) for x in "ABCD"]
        rows.append(dict(kind="hold", a="C", b="A", source="identity review"))
        records = [arm(self.panel, "A", "B", "hold")]
        data = self.search(*rows, start="A", records=records, hide=[("D", "A")])
        for name in ("comparisons", "groups", "context", "replicates"):
            self.assertFalse(table(data, name))
        self.assertEqual([r["person"] for r in table(data, "observations")], ["A"])
        for options in (dict(records=records), dict(hide=[("B", "A")])):
            with self.assertRaises(ValueError):
                report(self.panel, [self.header, *rows], trio=("A","B","D"), **options)

    def test_possible_order_differs_from_legacy_means(self):
        row = dict(person="D", kind="burial", release=self.panel.digest, early=-900, late=-850,
                   age_min=0, age_max=20, source="review")
        dates = [row, dict(row, person="A", early=-850, late=-800),
                 dict(row, person="B", early=-849, late=-840), dict(row, person="C", kind="hold")]
        calls = [call(x) for x in "ABCDE"]
        def search(**options):
            return self.search(*calls, dates=dates, backward=True, **options)
        self.assertEqual(set(by_target(search())), set("ABCE"))
        self.assertEqual(set(by_target(search(backward_by="burial"))), {"A"})
        self.assertEqual(set(by_target(search(backward_by="birth"))), {"A", "B"})
        self.assertEqual(table(search(backward_by="burial"), "people")[0]["order_early"], -900)
        self.assertFalse(by_target(search(backward_by="burial", hide=[("A","D")])))
        with self.assertRaisesRegex(ValueError, "Unknown starting"):
            search(start="E", backward_by="birth")

    def test_participants_and_backward_dates(self):
        panel = Panel(example())
        rows = [header(panel), *(call(x) for x in "XYZPN")]
        result = report(panel, rows, start="Y", backward=True)
        self.assertEqual(list(by_target(result)), ["Z"])
        result = report(panel, rows, start="N", backward=True, hide=[("Y","N")])
        self.assertEqual(list(by_target(result)), ["X","Z"])
        self.assertEqual(table(result, "people")[0]["kind"], "participant")
        result = report(panel, rows, start="P")
        self.assertEqual([r["kind"] for r in table(result, "context")], ["entry"])
        result = report(panel, rows, start="P", hide=[("Q","P")])
        self.assertFalse(table(result, "context"))
        with self.assertRaises(ValueError):
            report(panel, rows, trio=("X","Y","P"))

    def test_register_and_existing_placement_are_unchanged(self):
        panel = Panel(example())
        with TemporaryDirectory() as directory:
            state = Path(directory)/"checks.sqlite"
            first, = table(run(panel, state=state, person="P"), "queue")
            run(panel, state=state, person="P", returns=[response(first)])
            before = state.read_bytes(), snapshot(state, panel)[0], placements(panel, state=state)
            self.assertTrue(before[1])
            self.assertTrue(table(before[2], "intervals"))
            rows = [header(panel), *(call(x, system=s) for x in "XY" for s in ("mt","Y"))]
            data = report(panel, rows, start="X", state=state, records=[arm(panel,"X","Y")])
            self.assertCountEqual([r["kind"] for r in table(data, "context")], ["link", "arm"])
            self.assertEqual(len(table(data, "observations")), 4)
            self.assertEqual(len(table(data, "groups")), 2)
            self.assertEqual(before, (state.read_bytes(), snapshot(state, panel)[0],
                                      placements(panel, state=state)))
            self.assertEqual(panel.links, [])
            self.assertEqual(panel.digest, Panel(example()).digest)


class TransmissionTest(unittest.TestCase):
    def setUp(self):
        self.panel = Panel(fixture())
        self.data = [header(self.panel), tree(), tree("mt")]

    def inspect(self, sexes, *calls, records=(), dates=()):
        births = [birth(self.panel, x, sex) for x, sex in zip("ABC", sexes)]
        data = report(self.panel, [*self.data, *calls], trio=("A", "B", "C"),
                      records=[*births, *records], dates=dates)
        self.models = {r["model"]:r for r in table(data, "models")}
        self.paths = {(r["model"], r["a"]+r["b"], r["system"]):r for r in table(data, "transmissions")}
        self.assertEqual(len(self.models), 70)
        self.assertEqual(len(self.paths), 420)

    def path(self, pair, system, model="descent_1_1"):
        return self.paths[model, pair, system]["transmission"]

    def test_which_parent_transmits(self):
        self.inspect("FMM")
        self.assertEqual(self.path("AB","mt"), "required")
        self.assertEqual(self.path("AB","Y"), "excluded")
        self.assertEqual(self.path("BC","Y"), "required")
        self.assertEqual(self.path("AC","mt"), "excluded")
        self.assertEqual(self.path("BC","mt"), "excluded")
        self.assertEqual(self.path("AC","Y"), "excluded")
        self.inspect("FFM")
        self.assertEqual(self.path("AB","mt"), "required")
        self.assertEqual(self.path("AC","mt"), "required")
        self.assertEqual(self.path("AC","mt","descent_2_1"), "possible")
        self.assertEqual(self.path("AC","mt","separate_1_1"), "excluded")
        self.inspect("MMM")
        self.assertEqual(self.path("AB","Y"), "required")
        self.assertEqual(self.path("AC","Y"), "required")
        self.assertEqual(self.path("AB","Y","separate_1_1"), "unresolved")
        self.assertEqual(self.models["separate_1_1"]["status"], "role_conflict")

    def test_shared_mother_different_fathers(self):
        calls = [call("A"), call("C","K"), *(call(x,system="mt") for x in "ABC")]
        arms = [arm(self.panel, "B", x, "parent_child", "B") for x in "AC"]
        self.inspect("MFM", *calls, records=arms)
        self.assertEqual(self.models["parent_siblings"]["status"], "challenged")
        self.assertEqual(self.models["branches_1_1"]["status"], "open")
        self.assertEqual(self.models["descent_1_1"]["status"], "role_conflict")
        self.assertEqual(self.path("AC","Y","parent_siblings"), "required")
        self.assertEqual(self.path("AC","Y","branches_1_1"), "excluded")
        for name in ("parent_siblings", "branches_1_1"):
            self.assertEqual(self.path("AC","mt",name), "required")
            self.assertEqual(self.paths[name,"AC","mt"]["evidence"], "compatible")
        self.inspect("MFM", *calls, call("C",id="another"), records=arms)
        self.assertEqual(self.models["parent_siblings"]["status"], "open")
        self.assertEqual(self.paths["parent_siblings","AC","Y"]["evidence"], "review")

    def test_unknown_roles_are_joint_across_systems(self):
        self.inspect("M?M", call("A"), call("C","K"))
        self.assertEqual(self.path("AC","Y","branches_1_1"), "possible")
        row = self.models["branches_1_1"]
        self.assertEqual((row["assignments"], row["challenged"], row["status"]), (2,1,"open"))
        self.inspect("M?M", call("A"), call("C","K"), call("A",system="mt"), call("C","K","mt"))
        self.assertEqual(self.path("AC","mt","branches_1_1"), "possible")
        self.assertEqual(self.models["branches_1_1"]["status"], "challenged")
        self.inspect("M?M", call("A"), call("C","K",support="reported"))
        self.assertEqual(self.models["parent_siblings"]["status"], "open")

    def test_date_override_independent_of_observations(self):
        dates = [dict(person=x, kind="birth", early=y, late=y, age_min=0, age_max=0,
                      release=self.panel.digest, source="example") for x,y in zip("ABC",(995,990,1020))]
        self.inspect("MMM", call("A"), call("B"), dates=dates)
        self.assertEqual(self.models["descent_1_1"]["status"], "date_conflict")
        self.assertEqual(self.path("AB","Y"), "required")
        self.assertEqual(self.paths["descent_1_1","AB","Y"]["evidence"], "compatible")

    def test_outer_parent_with_unknown_direction_and_missing_dates(self):
        data = report(self.panel, self.data, trio=("A","B","C"), system="mt",
                      records=[arm(self.panel,"C","A","parent_child")])
        models = {r["model"]:r for r in table(data, "models")}
        for model in ("onlyAC_1", "onlyCA_1"):
            self.assertEqual(models[model]["dates"], "incomplete")
            self.assertEqual(models[model]["status"], "open")
        self.assertEqual(models["descent_1_1"]["status"], "role_conflict")
        self.assertEqual(len(table(data, "transmissions")), 210)


class LineageExchangeTest(unittest.TestCase):
    folder = Path(__file__).resolve().parents[1]/"examples"/"lineages"

    def setUp(self):
        self.target = Panel.read(self.folder/"union.jsonl")
        self.mapping = read(self.folder/"union-calls.jsonl")
        self.sources = {key:(Panel.read(self.folder/(key+".jsonl")),
                             read(self.folder/(key+"-calls.jsonl"))) for key in ("east","west")}

    def search(self, **options):
        return report(self.target, self.mapping, sources=self.sources, start="A", **options)

    def test_union_rebind_and_source_bytes(self):
        for rows in [self.mapping, *(r for _,r in self.sources.values())]:
            for row in rows[1:]:
                self.assertEqual(sha256((self.folder/row["source"]).read_bytes()).hexdigest(),
                                 row["source_sha256"])
        data = self.search()
        self.assertEqual(table(data, "summary")[0]["release"], self.target.digest)
        calls = table(data, "observations")
        self.assertEqual(len(calls), 8)
        common, = [r for r in calls if r["id"] == "A-Y"]
        origins = decode(common["origins"])
        self.assertEqual({r["network"] for r in origins}, {"east","west"})
        self.assertEqual({r["release"] for r in origins}, {p.digest for p,_ in self.sources.values()})
        self.assertEqual({r["assay"] for r in origins}, {"east inventory", "west inventory"})
        self.assertEqual([decode(r["members"]) for r in table(data, "groups")],
                         [["D", "P"], ["B", "C", "T"]])
        self.mapping[1:] = self.mapping[:0:-1]
        for _, rows in self.sources.values():
            rows[1:] = rows[:0:-1]
        self.assertEqual(data, self.search())
        result = report(self.target, self.mapping, sources=self.sources, start="P", backward=True)
        self.assertEqual(decode(table(result, "groups")[0]["members"]), ["A","D"])

    def test_source_holds_follow_identity(self):
        west, rows = self.sources["west"]
        rows.append(dict(kind="hold", a="A", b="B", source="unresolved identity"))
        data = self.search()
        self.assertNotIn("B", by_target(data))
        self.assertEqual(table(data, "context"), [])
        self.assertEqual(Panel.read(self.folder/"west.jsonl").digest, west.digest)

    def test_different_resolution_and_disagreement_survive_merge(self):
        _, rows = self.sources["east"]
        original = next(r for r in rows if r.get("id") == "A-Y")
        coarse = dict(original, id="coarse", branch="Y0", resolution="root")
        rows.extend([original, coarse])
        data = self.search()
        self.assertEqual(len(table(data, "observations")), 9)
        self.assertEqual(table(data,"replicates")[0]["shared"], "Y0")
        rows.append(dict(original, id="discordant", branch="Y2"))
        data = self.search()
        self.assertIn("conflict", [r["state"] for r in table(data,"replicates")])
        self.assertEqual([r["system"] for r in table(data, "groups")], ["mt"])

    def test_refuse_stale_or_ambiguous_rebinding(self):
        original = deepcopy(self.mapping)
        east = original[1]
        for change in (dict(target_release="0"*64), dict(source_release="0"*64),
                       dict(people={"A":"A","D":"A","P":"P"}), dict(people={"A":"A","D":"D"}),
                       dict(people={"A":"D","D":"A","P":"P"}), dict(people={"A":"A","D":"T","P":"P"}),
                       dict(people={"A":"P","D":"D","P":"A"}), dict(source="")):
            with self.subTest(change=change), self.assertRaises(ValueError):
                self.mapping[1] = dict(east, **change)
                self.search()
        self.mapping = original
        with self.assertRaises(ValueError):
            report(self.target, self.mapping, start="A")
        with self.assertRaises(ValueError):
            report(self.target, [header(self.target), call("A")], start="A")
        with self.assertRaises(ValueError):
            report(self.target, [*self.mapping, call("A")], sources=self.sources, start="A")
        self.sources["west"][1][0]["release"] = self.target.digest
        with self.assertRaises(ValueError):
            self.search()

    def test_command_line_examples_and_existing_output(self):
        with TemporaryDirectory() as directory:
            dest = Path(directory)/"report"
            command = [sys.executable, "-B", "-S", "-m", "genetic_network.lineages",
                       self.folder/"union.jsonl", self.folder/"union-calls.jsonl",
                       "--start", "A", "--out", dest]
            for name in self.sources:
                command.extend(["--source", name, self.folder/(name+".jsonl"),
                                self.folder/(name+"-calls.jsonl")])
            outcome = subprocess.run(command, capture_output=True, check=True)
            self.assertEqual(decode(outcome.stdout)["observations"], 8)
            original = (dest/"groups.tsv").read_bytes()
            self.assertEqual(len(original.splitlines()), 3)
            self.assertNotEqual(subprocess.run(command, capture_output=True).returncode, 0)
            self.assertEqual((dest/"groups.tsv").read_bytes(), original)
            trio = Path(directory)/"trio"
            command = [sys.executable, "-B", "-S", "-m", "genetic_network.lineages",
                       self.folder/"west.jsonl", self.folder/"west-calls.jsonl", "--trio", "A","B","C",
                       "--evidence", self.folder/"west-family.jsonl", "--out", trio]
            subprocess.run(command, capture_output=True, check=True)
            self.assertEqual(len((trio/"transmissions.tsv").read_bytes().splitlines()), 421)
            self.assertIn("parent_siblings\tfeasible\t1\t1\t1\tchallenged", (trio/"models.tsv").read_text())

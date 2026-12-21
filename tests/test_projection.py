"""An opt-in projection leaves source evidence unchanged."""
from copy import deepcopy
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from genetic_network.lineages import report
from genetic_network.lineages.evidence import Evidence
from genetic_network.lineages.projection import projection_header
from genetic_network.model import Panel, encode
from tests.test_lineages import by_target, call, fixture, header, table, tree


class ProjectionTests(unittest.TestCase):
    def setUp(self):
        self.panel = Panel(fixture())
        self.calls = [header(self.panel)] + [
            call(person, branch, tree="original", version="3", support="reported")
            for person, branch in (("D","G"), ("E","G1"), ("A","K"))]
        base = Evidence(self.panel, self.calls)
        self.keys = {v["person"]: k for k, v in base.observations.items()}
        self.projection = [projection_header(self.panel, base), tree(aliases={}),
            dict(kind="project", system="Y", tree="synthetic", version="1",
                 observations={k:r["branch"] for k,r in base.observations.items()})]

    def search(self, person="D", **kwargs):
        return report(self.panel, self.calls, start=person, projection=self.projection, **kwargs)

    def test_direct_only(self):
        original = deepcopy(self.calls)
        result = self.search()
        self.assertEqual(by_target(result)["E"]["state"], "ancestor")
        self.assertEqual(by_target(result)["A"]["state"], "ancestor")
        self.assertEqual(table(result,"groups")[0]["tree"], "synthetic")
        self.assertEqual(by_target(self.search("E"))["D"]["state"], "descendant")
        self.assertEqual(by_target(self.search("E"))["A"]["finding"], "unresolved")
        self.assertEqual(table(self.search(labels_only=True),"groups"), [])
        self.assertEqual({r["tree"] for r in table(result,"observations")}, {"original"})
        self.assertEqual(self.calls, original)
        self.projection[1:] = self.projection[1:][::-1]
        self.assertEqual(result, self.search())
        self.assertNotIn(self.keys["E"], {r["key"] for r in
            table(self.search(hide=[("D","E")]),"projection")})

    def test_missing_crosswalk_falls_back(self):
        del self.projection[2]["observations"][self.keys["E"]]
        self.assertEqual(by_target(self.search())["E"]["state"], "different_label")
        self.assertEqual(by_target(self.search())["A"]["state"], "ancestor")

    def test_stale_unreviewed_duplicate_and_alias(self):
        saved = deepcopy(self.projection)
        for mutate in (lambda h,t,m: h.update(release="bad"),
                       lambda h,t,m: h.update(observations_sha256="bad"),
                       lambda h,t,m: m["observations"].update({self.keys["D"]:"K"}),
                       lambda h,t,m: t.update(aliases={"legacy":"G"}),
                       lambda h,t,m: t["parents"].update(G="K"),
                       lambda h,t,m: m.update(system="mt"),
                       lambda h,t,m: self.projection.append(m)):
            self.projection = deepcopy(saved)
            mutate(*self.projection)
            with self.assertRaises(ValueError):
                self.search()

    def test_no_override_of_flags_support_or_different_versions(self):
        for changed in (dict(flags=["caution"]), dict(support="supported"),
                        dict(method="markers"), dict(version="other")):
            calls = deepcopy(self.calls)
            calls[1].update(changed)
            self.projection[0] = projection_header(self.panel, Evidence(self.panel, calls))
            with self.assertRaises(ValueError):
                report(self.panel, calls, start="D", projection=self.projection)

    def test_cli_and_no_default_output_change(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            for name, rows in (("p",fixture()), ("c",self.calls), ("x",self.projection)):
                (root / name).write_text("".join(encode(r)+"\n" for r in rows))
            for name, args in (("old", []), ("new", ["--projection",str(root/"x")])):
                subprocess.run([sys.executable, "-B", "-m", "genetic_network.lineages",
                                root/"p", root/"c", "--start", "D", "--out", root/name, *args],
                               check=True, stdout=subprocess.PIPE)
            self.assertFalse((root/"old/projection.tsv").exists())
            self.assertIn("synthetic", (root/"new/projection.tsv").read_text())
            self.assertEqual((root/"old/observations.tsv").read_bytes(), (root/"new/observations.tsv").read_bytes())

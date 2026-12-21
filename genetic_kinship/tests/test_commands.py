"""Exercise the two user interfaces on an artificial path and panel."""
import csv
from importlib.util import find_spec
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from test_kinship import example


def read(folder, table):
    with (folder / (table + ".tsv")).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


class Commands(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.tmp = Path(directory.name)
        self.out = self.tmp / "results"
        self.obs = self.tmp / "family.npz"
        self.ids = list("ABCDEF")
        self.data = example(6)

    def observations(self, **changes):
        fields = dict(release="synthetic", people=self.ids, assays=self.ids,
                      marker_stage="unspaced", **self.data)
        fields.update(changes)
        np.savez(self.obs, **fields)

    def invoke(self, *mode, output=None, trio="BCD", ids=None, block_network=False):
        if block_network:
            script = ("import sys; sys.modules['genetic_network'] = None; "
                      "from genetic_kinship.__main__ import main; main()")
            entry = ["-c", script]
        else:
            entry = ["-m", "genetic_kinship"]
        return subprocess.run([sys.executable, "-B", *entry, *mode, "--trio", *trio,
                               "--path", *(ids or self.ids), "--observations", self.obs,
                               "--out", output or self.out], capture_output=True, text=True)

    def test_no_discovery_dependency_or_implicit_network_checks(self):
        self.observations()
        result = self.invoke("path", block_network=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        summary, = read(self.out, "summary")
        self.assertEqual(summary["network_checks"], "none")
        self.assertEqual(summary["parent_child_links"], "assumed")
        self.assertEqual(len(read(self.out, "path_assessment")), 12)
        self.assertEqual(len(read(self.out, "path_histories")), 2*(5+2*12+2*28+64))
        self.assertFalse((self.out / "models.tsv").exists())
        self.assertNotEqual(self.invoke("path").returncode, 0)
        missing = self.tmp / "missing"
        result = self.invoke("network", self.tmp / "panel", output=missing, block_network=True)
        self.assertIn("requires genetic-network-discovery", result.stderr)
        self.assertFalse(missing.exists())

    def test_path_inputs(self):
        self.observations()
        for options in (dict(trio="ACE"), dict(ids="EBCDFA"), dict(ids="ABCDEA")):
            self.assertNotEqual(self.invoke("path", **options).returncode, 0)
        self.observations(marker_stage="spaced")
        self.assertIn("unspaced", self.invoke("path").stderr)
        self.assertFalse(self.out.exists())

    @unittest.skipUnless(find_spec("genetic_network"), "Optional Discovery adapter")
    def test_reviewed_path_matches_standalone_and_preserves_holds(self):
        from genetic_network.model import Panel, encode
        panel = self.tmp / "panel.jsonl"
        evidence = self.tmp / "evidence.jsonl"
        records = [dict(kind="panel", schema=1, build="synthetic", name="test", min_cm=4)]
        records.extend(dict(kind="person", id=x, assay=x, date="unknown", mean_ce=1000,
                            review="test", root=False, reserved=False) for x in self.ids)
        panel.write_text("".join(encode(r)+"\n" for r in records))
        release = Panel.read(panel).digest
        arms = [dict(kind="arm", release=release, a=a, b=b, evidence="parent_child",
                     markers=None, detection=None, copy="unknown", parent="unknown", source="test")
                for a, b in zip(self.ids, self.ids[1:])]
        command = ("network", panel, "--evidence", evidence)

        def rejected(links, reason, **changes):
            self.observations(**({"release": release} | changes))
            evidence.write_text("".join(encode(r)+"\n" for r in links))
            result = self.invoke(*command)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(reason, result.stderr)
            self.assertFalse(self.out.exists())

        rejected(arms[:-1], "parent_child")
        rejected(arms, "release", release="another")
        rejected(arms, "assays", assays=self.ids[::-1])
        for a, b in ("AF", "BD"):
            rejected(arms + [dict(arms[0], a=a, b=b, evidence="hold")], "Identity hold")
        evidence.write_text("".join(encode(r)+"\n" for r in arms))
        before = {p: p.read_bytes() for p in (panel, evidence, self.obs)}
        result = self.invoke(*command)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(len(read(self.out, "models")), 70)
        self.assertEqual(len(read(self.out, "scores")), 420)
        self.assertEqual({r["decision"] for r in read(self.out, "assessment")}, {"review_only"})
        plain = self.tmp / "plain"
        result = self.invoke("path", output=plain)
        self.assertEqual(result.returncode, 0, result.stderr)
        for table in ("path_markers.tsv", "path_assessment.tsv", "path_histories.tsv"):
            self.assertEqual((self.out / table).read_bytes(), (plain / table).read_bytes())
        self.assertEqual(before, {p: p.read_bytes() for p in before})


if __name__ == "__main__":
    unittest.main()

"""Exercise screening commands and the separate, read-only result comparison."""
from contextlib import redirect_stdout, redirect_stderr
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from adaptive_kinship import IMPLEMENTATION, __version__, panels
from adaptive_kinship.__main__ import main
from adaptive_kinship.pedigree_model import engine, models
from synthetic_panel import fixture


class Commands(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.panel = self.root / "panel"
        fixture(self.panel)

    def command(self, mode, *extras):
        args = [mode, "--roster", self.panel / "panel.tsv", "--archive", self.panel / "panel.npz",
                "--snp", self.panel / "markers.snp", "--out", self.root / mode, *extras]
        with redirect_stdout(StringIO()):
            main(list(map(str, args)))

    def rejected(self, reason, *args):
        with redirect_stderr(StringIO()) as log, self.assertRaises(SystemExit) as stop:
            self.command(*args)
        self.assertEqual(stop.exception.code, 2)
        self.assertIn(reason, log.getvalue())

    def snapshot(self, folder):
        return {p: (p.stat().st_mtime_ns, panels.digest(p)) for p in folder.rglob("*") if p.is_file()}

    def test_screen(self):
        self.command("screen", "--all-pairs")
        out = self.root / "screen"
        self.assertEqual(panels.digest(out / "implementation.tsv"), IMPLEMENTATION)
        self.assertEqual(len(panels.read(out / "all_pairs.tsv")), 496)
        summary, = panels.read(out / "summary.tsv")
        self.assertEqual([int(summary[k]) for k in ("scored", "damage", "low_overlap")], [435, 30, 31])
        before = self.snapshot(out)
        self.command("screen", "--all-pairs", "--replay")
        self.rejected("fresh output", "screen")
        self.rejected("original --all-pairs", "screen", "--replay")
        self.assertEqual(before, self.snapshot(out))

    def test_stability(self):
        args = ["stability", "--moments", self.root / "moments.npz"]
        self.command(*args)
        out = self.root / "stability"
        self.assertEqual({r["id1"]: r["evidence"] for r in panels.read(out / "pairs.tsv")},
                         {"S00": "stable", "S02": "genome", "S04": "check_identity"})
        self.assertEqual(len(panels.read(out / "draws.tsv")), 40)
        before = self.snapshot(out)
        self.command(*args, "--replay", "--workers", 2)
        self.assertEqual(before, self.snapshot(out))
        (out / "tracks.tsv").write_text("changed")
        self.rejected("Replay mismatch in tracks.tsv", *args, "--replay")
        self.assertEqual((out / "tracks.tsv").read_text(), "changed")

    def test_background(self):
        cache = self.root / "cache"
        args = ["background", "--cache", cache]
        self.command(*args)
        block, = cache.rglob("part-*.tsv")
        self.assertEqual(len(panels.read(block)), 435)
        before = self.snapshot(self.root)
        self.command(*args, "--replay")
        self.assertEqual(before, self.snapshot(self.root))
        block.write_text("changed")
        self.rejected("Changed marker checkpoint", *args, "--replay")

    def test_protect_inputs(self):
        before = self.snapshot(self.panel)
        self.rejected("separate file", "screen", "--moments", self.panel / "panel.npz")
        self.rejected("separate locations", "background", "--cache", self.root / "background/store")
        self.rejected("invalid choice", "stability", "--workers", 0)
        self.assertEqual(before, self.snapshot(self.panel))
        file = self.root / "foreign.npz"
        np.savez(file, key="different")
        prior = file.read_bytes()
        self.rejected("different inputs", "screen", "--moments", file)
        self.assertEqual(prior, file.read_bytes())

    def test_implementation(self):
        with redirect_stdout(StringIO()) as log, self.assertRaises(SystemExit) as stop:
            main(["--version"])
        self.assertEqual(stop.exception.code, 0)
        self.assertEqual(log.getvalue().strip(), "adaptive-kinship " + __version__)
        self.assertEqual(len(list(models())), 31)
        self.assertIsNotNone(engine(self.root))

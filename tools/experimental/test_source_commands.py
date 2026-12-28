"""Exercise both the source module commands and the original script paths."""
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


ROOT = Path(__file__).resolve().parents[2]
COMMANDS = ("poseidon_to_roster", "pack_panel", "merge_panels", "select_cohort", "format_network",
            "prescreen_global", "stage2_validate", "scan_consensus", "profile_scan")


class SourceCommands(unittest.TestCase):
    def test_module_and_original_script_help(self):
        with TemporaryDirectory() as tmp:
            for name in COMMANDS:
                with self.subTest(name=name):
                    python = [sys.executable, "-B"]
                    if name in ("select_cohort", "format_network", "poseidon_to_roster"):
                        python.append("-S")
                    module = subprocess.check_output([*python, "-m", f"tools.{name}", "--help"],
                                                     cwd=ROOT, text=True)
                    script = ROOT / "tools" / "experimental" / f"{name}.py"
                    legacy = subprocess.check_output([*python, script, "--help"], cwd=tmp, text=True)
                    self.assertTrue(module.startswith("usage:"))
                    self.assertEqual(module, legacy)

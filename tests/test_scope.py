"""Keep new work independent of the archived studies, including in source releases."""
import ast
from collections import Counter
from hashlib import sha256
import os
from pathlib import Path
import re
import unittest


ROOT = Path(__file__).resolve().parents[1]
# These uses and legacy_applications.sha256 describe the archive at cf2993e.
# Retire entries as studies move out. Never extend them for new research.
LEGACY_USES = {
    "tests/test_atlas_census.py": ("applications",),
    "tests/test_guides.py": ("applications",),
    "tests/test_update.py": (
        "from applications.jewish.update.build import original",
        "from applications.jewish.update.evidence import EVIDENCE, OUT, load, short_tract",
        "from applications.jewish.update.handoff import carry",
    ),
    "tools/install_checks.py": ("applications/jewish/update/outputs/panel.jsonl",),
    "verify.py": (
        "from applications.jewish.prepare import prepare",
        "from applications.jewish.measurement.verify import verify as verify_measurement",
        "from applications.jewish.update.verify import verify as verify_update",
        "from applications.jewish.replay import OUT, report",
        "from applications.jewish.automation.prepare import OUT as AUTOMATIC, prepare as rebuild",
        "from applications.jewish.automation.replay import report as replay",
        "applications/complex_kinship",
    ),
}


def archive_uses(path):
    for node in ast.walk(ast.parse(path.read_bytes(), filename=str(path))):
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            names = [alias.name for alias in node.names]
            if isinstance(node, ast.ImportFrom) and node.module:
                names = [node.module]
            if any(name.split(".")[0] == "applications" for name in names):
                yield ast.unparse(node)
        elif isinstance(node, ast.Constant) and isinstance(node.value, str):
            if re.search(r"(^|/)applications([/.]|$)", node.value.replace("\\", "/")):
                yield node.value


class ToolkitScope(unittest.TestCase):
    def test_frozen_archive(self):
        rows = (ROOT / "tests/legacy_applications.sha256").read_text("utf-8").splitlines()
        frozen = {name: digest for digest, name in (row.split("  ", 1) for row in rows)}
        archive = ROOT / "applications"
        self.assertFalse(archive.is_symlink())
        for path in archive.rglob("*"):
            name = path.relative_to(ROOT).as_posix()
            self.assertFalse(path.is_symlink(), name)
            if path.is_dir() or (path.parent.name == "__pycache__" and path.suffix == ".pyc"):
                continue
            if name not in frozen:
                self.fail(f"New file {name} belongs in the study repository.")
            self.assertEqual(sha256(path.read_bytes()).hexdigest(), frozen[name],
                             f"Keep {name} frozen. Extend the study in its own repository.")

    def test_no_new_archive_dependencies(self):
        here = Path(__file__).resolve()
        for folder, dirs, files in os.walk(ROOT):
            if "pyvenv.cfg" in files:
                dirs.clear()
                continue
            dirs[:] = [d for d in dirs if not d.startswith(".") and
                       d not in {"__pycache__", "build", "dist", "work"} and
                       Path(folder) / d != ROOT / "applications"]
            for file in files:
                path = Path(folder) / file
                if path.suffix != ".py" or path == here:
                    continue
                name = path.relative_to(ROOT).as_posix()
                added = Counter(archive_uses(path)) - Counter(LEGACY_USES.get(name, ()))
                self.assertFalse(added, f"{name} depends on archived research: {list(added)}. "
                                        "Use caller inputs or synthetic tests.")

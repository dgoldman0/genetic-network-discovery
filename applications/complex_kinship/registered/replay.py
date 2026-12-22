"""Run the unchanged 0.1.0 checks with the exact sources named by the study."""
from argparse import ArgumentParser
import csv
from hashlib import sha256
from pathlib import Path
import runpy
from shutil import copyfile
import subprocess
import sys
from tempfile import TemporaryDirectory

SAVED = Path(__file__).resolve().parent
PILOT = SAVED.parent
ROOT = PILOT.parents[1]
FIFTH = PILOT / "fifth_relative"
# Preserve the registered inputs replaced since the trials.
ORIGINALS = {
    PILOT / "verify.py": SAVED / "four.py",
    FIFTH / "verify.py": SAVED / "five.py",
    ROOT / "genetic_kinship/__main__.py": SAVED / "kinship_cli.py",
    ROOT / "genetic_kinship/__init__.py": SAVED / "kinship_init.py",
    ROOT / "genetic_kinship/network.py": SAVED / "kinship_network.py",
    ROOT / "genetic_kinship/markers.py": SAVED / "kinship_markers.py",
    ROOT / "genetic_kinship/pyproject.toml": SAVED / "kinship.toml",
}


def stage(directory):
    """Use the archived manifests as the allowlist and verify every byte before running."""
    for study in (PILOT, FIFTH):
        with (study/"outputs/inputs.tsv").open(encoding="utf-8", newline="") as f:
            for record in csv.DictReader(f, delimiter="\t"):
                path = (ROOT / record["file"]).resolve()
                dest = directory / path.relative_to(ROOT)
                data = ORIGINALS.get(path, path).read_bytes()
                if len(data) != int(record["size"]) or sha256(data).hexdigest() != record["sha256"]:
                    raise ValueError("Changed registered input " + record["file"])
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_bytes(data)
        target = directory / study.relative_to(ROOT)
        (target/"outputs").mkdir(exist_ok=True)
        copyfile(study/"checksums.sha256", target/"checksums.sha256")
        for path in (study/"outputs").glob("*.tsv"):
            copyfile(path, target/"outputs"/path.name)


def check(study):
    parser = ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--outputs", type=Path, default=study/"outputs")
    parser.add_argument("--replay", type=Path)
    args = parser.parse_args()
    if args.outputs.resolve() != (study/"outputs").resolve():
        # New simulations record the current tree. Use its actual source paths.
        runpy.run_path(str(ORIGINALS[study/"verify.py"]), run_name="__main__")
        return
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        stage(root)
        cmd = [sys.executable, "-B", "-S", root/study.relative_to(ROOT)/"verify.py"]
        if args.replay:
            cmd.extend(["--replay", args.replay.resolve()])
        subprocess.run(cmd, check=True)


if __name__ == "__main__":
    parser = ArgumentParser(description="Stage both registered studies for exact numerical replay")
    parser.add_argument("destination", type=Path, help="New directory")
    output = parser.parse_args().destination
    output.mkdir(parents=True)
    stage(output)

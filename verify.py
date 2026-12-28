"""Verify the standalone tool. Optionally reconstruct the public panel from its pinned source."""
import argparse
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys
import unittest

from applications.jewish.prepare import prepare
from applications.jewish.measurement.verify import verify as verify_measurement
from applications.jewish.update.verify import verify as verify_update
from applications.jewish.replay import OUT, report
from applications.jewish.automation.prepare import OUT as AUTOMATIC, prepare as rebuild
from applications.jewish.automation.replay import report as replay
from genetic_network.workflow import run
from genetic_network.model import Panel, require


def compare(root, expected=OUT):
    for item in root.iterdir():
        require(item.read_bytes() == (expected/item.name).read_bytes(), item.name)


def verify(source=None):
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        if source is not None:
            prepare(source, root/"import")
            compare(root/"import")
            rebuild(source, root/"rebuild")
            compare(root/"rebuild",AUTOMATIC)
        report(root/"results")
        compare(root/"results")
        archive = Panel.read(AUTOMATIC/"panel.jsonl")
        require(archive.digest == "09aa7b6400f4d38831ed2c9b681bfe64b7683706b6f0f4d744b67ee632ad187d",
                "Unexpected replay panel")
        replay(root/"automatic")
        compare(root/"automatic",AUTOMATIC)
    print("Verified all 325 withheld pair surveys, single-origin expansion and placement coverage.")
    panel = Panel.read(OUT/"panel.jsonl")
    require(panel.digest == "07b5c6b7c7fc692dc391e138c5a5ef072870a4f172bc8e46b7c2c914e54ff299",
            "Unexpected release")
    require(len({tuple(sorted((e.a, e.b))) for e in panel.links})==69 and len(panel.links)==122,
            "Replicated segment count")
    counts = Counter(p.source for p in panel.candidates.values())
    require(counts=={"08_single_seed":287, "07_incremental":12, "04_backward":622}, counts)
    results = run(panel)
    require(results["summary"][0][0]["eligible"]==296, "Expected available comparisons")
    batch = results["queue"][0]
    require(len({q["target"] for q in batch}) == len({q["origin"] for q in batch}) == len(batch)==6,
            "Batch diversity")
    require(all(q["onward"] and q["peers"]>=5 for q in batch), "Batch opportunities")
    starts = Counter(who for r in panel.entries for who in (r.a,r.b))
    require(len(panel.modern)==1916 and len(starts)==619, "Coverage")
    for person in sorted(panel.modern):
        tables = run(panel, person=person)
        require(tables["summary"][0][0]["origins"] == starts[person], person)
        require(all(not {r["origin"],r["target"]} & panel.reserved for r in tables["queue"][0]),
                "Protected comparison")
    print("Verified the archived example, both search modes, six local nominations and 1,916 public starts.")
    if source is not None:
        print("Every imported file agrees with the pinned public study.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="local Jewish population study repository")
    parser.add_argument("--all", action="store_true",
                        help="also run Kinship, Adaptive Kinship and source tool tests")
    args = parser.parse_args()
    result = unittest.TextTestRunner().run(unittest.defaultTestLoader.discover(str(Path(__file__).parent/"tests")))
    require(result.wasSuccessful(), "Failed controls")
    verify(args.source)
    verify_update(args.source)
    verify_measurement(args.source)
    pilot = Path(__file__).resolve().parent/"applications/complex_kinship"
    for script in ("verify.py", "fifth_relative/verify.py"):
        subprocess.run([sys.executable, "-B", "-S", pilot/script], check=True)
    if args.all:
        for suite in ("genetic_kinship/tests", "adaptive_kinship/tests", "tools/experimental"):
            print(f"Checking {suite}", flush=True)
            subprocess.run([sys.executable, "-B", "-m", "unittest", "discover", "-s", suite, "-v"],
                           cwd=Path(__file__).resolve().parent, check=True)

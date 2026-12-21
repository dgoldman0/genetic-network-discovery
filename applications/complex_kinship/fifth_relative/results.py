"""Read and tabulate the paired fifth-relative experiment with the standard library."""

from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PILOT = HERE.parent
ROOT = PILOT.parents[1]
sys.path[:0] = [str(PILOT), str(ROOT)]

from analysis import (DRAWS, EXTRA, MARGIN, MASKS, MODES, SEED, TRUTH, contrast, decisions,
                      inputs as original_inputs, read, save, summarize)

DESIGN = "6cdc7915128fe33c341e2cbce030e2121e0da985"
PARENT = "44732019229b42f7d8fc8c98cfe227a103486125"
VIEWS = (4, 5)
TABLES = ("inputs", "environment", "models", "fits", "summary", "decisions", "changes", "reviews",
          "omissions")
REVIEWS = ("stable_preference", "ambiguous", "marker_disagreement", "chromosome_sensitive",
           "sensitivity_unavailable", "insufficient_data")


def check(test, message):
    if not test:
        raise ValueError(message)


def inputs():
    yield from original_inputs()
    pkg = ROOT / "genetic_kinship"
    files = [PILOT/"copies.py", PILOT/"outputs"/"fits.tsv", PILOT/"outputs"/"models.tsv",
             pkg/"reporting"/"__init__.py", pkg/"tests"/"test_reporting.py",
             pkg/"pyproject.toml", HERE/"DESIGN.md", *HERE.glob("*.py")]
    for path in sorted(files):
        data = path.read_bytes()
        yield dict(file=path.relative_to(ROOT).as_posix(), size=len(data), sha256=sha256(data).hexdigest())


def key(row):
    return row["truth"], int(row["draw"]), int(row["mask"]), row["markers"]


def archive():
    return {key(r): r for r in read(PILOT/"outputs"/"fits.tsv")}


def match_original(row, base, names):
    check(row["map_sha256"] == base["map_sha256"] and int(row["sites"]) == int(base["sites"]),
          f"Marker selection changed in {key(row)}")
    if int(row["people"]) == 4:
        check(int(row["fewest_calls"]) == int(base["fewest_calls"]) and
              all(abs(float(row[k])-float(base[k])) <= 1e-8 for k in names),
              f"Four-person scores changed in {key(row)}")


def outcomes(fits):
    groups = defaultdict(list)
    pairs = defaultdict(dict)
    summaries, tests, changes, reviews = [], [], [], []
    for r in fits:
        view = int(r["people"])
        groups[view].append(r)
        pairs[key(r)][view] = r

    for view in VIEWS:
        summary = list(summarize(groups[view]))
        summaries.extend(dict(people=view, **s) for s in summary)
        tests.extend(dict(people=view, **d) for d in decisions(summary))

    paired = defaultdict(Counter)
    for (truth, _, mask, mode), p in pairs.items():
        correct = [p[view]["retained"] == TRUTH[truth] for view in VIEWS]
        label = {(True, True): "both", (False, True): "gained",
                 (True, False): "lost", (False, False): "neither"}[tuple(correct)]
        paired[truth, mask, mode][label] += 1
    for (truth, mask, mode), counts in sorted(paired.items()):
        changes.append(dict(truth=truth, mask=mask, markers=mode,
                            **{k: counts[k] for k in ("both", "gained", "lost", "neither")}))

    # Each shared review concerns two marker selections on a single family.
    by_family = defaultdict(Counter)
    for r in fits:
        if r["markers"] == "all":
            counts = by_family[int(r["people"]), r["truth"], int(r["mask"])]
            counts[r["review"]] += 1
            if r["review"] == "stable_preference":
                counts["correct" if r["preference"] == TRUTH[r["truth"]] else "wrong"] += 1
            counts["different"] += r["different_leaders"] == "yes"
    for (view, truth, mask), counts in sorted(by_family.items()):
        reviews.append(dict(people=view, truth=truth, mask=mask,
                            **{k: counts[k] for k in (*REVIEWS, "correct", "wrong", "different")}))
    return dict(summary=summaries, decisions=tests, changes=changes, reviews=reviews)

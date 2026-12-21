"""Summarize predeclared model contrasts from the compact synthetic score table."""
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
TRUTH = dict(half="LRL_", full="LRL_0", brothers="brothers", son="son", father="father")
EXTRA = ("brothers", "son", "father")
MODES = ("all", "tv")
MASKS = (90, 40)
DRAWS = 32
TOL = 1e-5
MARGIN = 2.
SEED = 18272026
DESIGN = "619ac1f9b4be397a41c2e2dd866732e3cad9ba46"


def save(path, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def inputs():
    pkg = ROOT / "genetic_kinship"
    files = [HERE/"DESIGN.md", HERE/"analysis.py", HERE/"run.py", HERE/"verify.py",
             pkg/"tests"/"test_experimental.py", *pkg.glob("*.py"), *pkg.glob("*.cpp")]
    for p in sorted(files):
        data = p.read_bytes()
        yield dict(file=p.relative_to(ROOT).as_posix(), size=str(len(data)), sha256=sha256(data).hexdigest())


def leaders(values, margin=TOL):
    if not values:
        return []
    best = max(values.values())
    return sorted(k for k, v in values.items() if best-v <= margin)


def contrast(row, routes):
    """B and D share a child in every generating history."""
    if row["status"] != "review_only":
        return dict(extra_gap="NA", best_simple="none", best="none", retained="none",
                    simple_bd="missing", expanded_bd="missing")
    scores = {key: float(row[key]) for key in routes}
    simple = {key: score for key, score in scores.items() if key not in EXTRA}
    old, new = leaders(simple), leaders(scores)

    def relationship(best):
        kinds = {routes[key] for key in best}
        return kinds.pop() if len(kinds) == 1 else "mixed"

    gap = max(scores[key] for key in EXTRA) - max(simple.values())
    return dict(extra_gap=f"{gap:.10f}", best_simple=",".join(old), best=",".join(new),
                retained=",".join(leaders(scores, MARGIN)),
                simple_bd=relationship(old), expanded_bd=relationship(new))


def summarize(fits):
    groups = defaultdict(list)
    for r in fits:
        groups[r["truth"], int(r["mask"]), r["markers"]].append(r)
    for (truth, mask, mode), group in sorted(groups.items()):
        correct = TRUTH[truth]
        counts = Counter()
        for r in group:
            if r["status"] != "review_only":
                counts["missing"] += 1
                continue
            gap = float(r["extra_gap"])
            counts["extra" if gap > MARGIN else "simple" if gap < -MARGIN else "open"] += 1
            best, retained = r["best"].split(","), r["retained"].split(",")
            counts["correct_first"] += best == [correct]
            counts["correct_sole"] += retained == [correct]
            counts["wrong_sole"] += len(retained) == 1 and correct not in retained
            counts["excluded"] += correct not in retained
            counts["unresolved"] += len(retained) > 1
            counts["ties"] += len(best) > 1
            counts["brothers_sole"] += retained == ["brothers"]
            counts["stable"] += int(r["stable_omissions"]) == 22
            for name in EXTRA:
                counts[name+"_first"] += best == [name]
            for view in ("simple_bd", "expanded_bd"):
                kind = r[view]
                counts[view+"_"+("siblings" if kind in ("full", "half") else kind)] += 1
        keys = ("extra simple open missing correct_first correct_sole wrong_sole excluded "
                "unresolved ties brothers_first son_first father_first brothers_sole stable "
                "simple_bd_parents simple_bd_grand simple_bd_siblings simple_bd_mixed "
                "expanded_bd_parents expanded_bd_grand expanded_bd_siblings expanded_bd_mixed").split()
        yield dict(truth=truth, mask=mask, markers=mode, total=len(group),
                   **{key: counts[key] for key in keys})


def decisions(summary):
    rows = {r["truth"]: r for r in summary if r["mask"] == 90 and r["markers"] == "all"}
    for test, field, controls in (("extra_path", "extra", ("half", "full")),
                                  ("identify_brothers", "brothers_sole", ("son", "father"))):
        got = rows["brothers"][field]
        false = sum(rows[k][field] for k in controls)
        missing = sum(rows[k]["missing"] for k in ("brothers", *controls))
        status = "incomplete" if missing else "pass" if got >= 24 and false <= 3 else "fail"
        yield dict(test=test, positives=got, positive_n=DRAWS, minimum=24, controls=",".join(controls),
                   false=false, control_n=2*DRAWS, maximum=3, missing=missing, outcome=status)

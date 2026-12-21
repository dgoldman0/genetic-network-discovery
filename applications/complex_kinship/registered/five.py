"""Verify paired results, rankings and uncertainty without the numerical package."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
from math import isfinite
from pathlib import Path

from results import (DESIGN, DRAWS, HERE, MARGIN, MASKS, MODES, PARENT, PILOT, SEED,
                     TABLES, TRUTH, VIEWS, archive, check, contrast, inputs, key,
                     match_original, outcomes, read)


def manifest(folder):
    return "".join(f"{sha256((folder / (name+'.tsv')).read_bytes()).hexdigest()}  {name}.tsv\n"
                   for name in TABLES)


def formatted(rows):
    return [{k: str(v) for k, v in row.items()} for row in rows]


def inventory():
    for model in read(PILOT/"outputs"/"models.tsv"):
        if model["name"] == "RLR_1":
            continue
        four = model["edges"]
        five = set(four.replace("P5>", "H>").split(",")) | {"H>D"}
        yield dict(name=model["name"], bd=model["bd"], four=four, five=",".join(sorted(five)))


def verify_row(r, routes):
    check(all(r[k] == v for k, v in contrast(r, routes).items()), "Ranking or margin")
    if r["status"] == "insufficient_data":
        check(int(r["fewest_calls"]) == 0 and r["ranking"] == "insufficient_data" and
              all(r[n] == "NA" for n in (*routes, "gap")), "Missing data")
    else:
        scores = sorted((float(r[n]) for n in routes), reverse=True)
        check(r["status"] == "review_only" and all(map(isfinite, scores)) and
              0 < int(r["fewest_calls"]) <= int(r["sites"]), "Unusable scores")
        gap = scores[0]-scores[1]
        ranking = ("tied" if gap <= .00001 else
                   "close_alternatives" if gap <= MARGIN else "single_preference")
        check(float(r["gap"]) == gap and r["ranking"] == ranking, "Gap or uncertainty")
    tested = int(r["tested"])
    check(tested == (22 if r["status"] == "review_only" else 0), "Omission count")
    for field in ("changed_leaders", "changed_retained"):
        changed = [] if r[field] == "none" else list(map(int, r[field].split(",")))
        check(changed == sorted(set(changed)) and all(1 <= c <= tested for c in changed), field)
        if field == "changed_leaders":
            check(tested-len(changed) == int(r["stable_omissions"]), "Stable lead count")


def verify_review(a, b):
    different, preference = "NA", "none"
    if "insufficient_data" in (a["status"], b["status"]):
        status = "insufficient_data"
    else:
        different = "yes" if a["best"] != b["best"] else "no"
        left, right = (set(r["retained"].split(",")) for r in (a, b))
        if left.isdisjoint(right):
            status = "marker_disagreement"
        elif len(left | right) > 1:
            status = "ambiguous"
        elif any(r["changed_retained"] != "none" for r in (a, b)):
            status = "chromosome_sensitive"
        else:
            status = "stable_preference"
            preference, = left
    for r in (a, b):
        check((r["review"], r["different_leaders"], r["preference"]) ==
              (status, different, preference), "Inconsistent combined review")


def verify_omissions(records, by_key, routes):
    expected = {}
    for pair, fit in by_key.items():
        for field, when_changed in (("best", "changed_leaders"), ("retained", "changed_retained")):
            if fit[when_changed] != "none":
                for c in fit[when_changed].split(","):
                    expected.setdefault((pair, int(c)), set()).add(field)
    for r in records:
        pair = key(r), int(r["people"])
        changes = expected.pop((pair, int(r["omit"])))
        original = by_key[pair]
        check(changes == {k for k in ("best", "retained") if r[k] != original[k]}, "Omission changes")
        leaders, retained = (r[k].split(",") for k in ("best", "retained"))
        gap = float(r["gap"])
        check(0 <= gap and isfinite(gap) and set(leaders) <= set(retained) <= routes.keys()
              and leaders == sorted(set(leaders)) and retained == sorted(set(retained))
              and (len(leaders) > 1) == (gap <= .00001)
              and (len(retained) > 1) == (gap <= MARGIN), "Omission ranking")
    check(not expected, "Missing changed omission")


def verify(folder, replay=None):
    def rows(name):
        return read(folder/(name+".tsv"))

    check(rows("inputs") == formatted(inputs()), "Protocol, software or parent data changed")
    env, = rows("environment")
    check((env["design"], env["parent"], env["generator"], int(env["seed"])) ==
          (DESIGN, PARENT, "PCG64", SEED), "Run identity")
    models = rows("models")
    check(models == list(inventory()) and len(models) == 14, "Constraint or model names")
    routes = {m["name"]: m["bd"] for m in models}
    fits = rows("fits")
    original = archive()
    by_key = {(key(r), int(r["people"])): r for r in fits}
    expected = set(product(product(TRUTH, range(DRAWS), MASKS, MODES), VIEWS))
    check(len(fits) == len(by_key) and by_key.keys() == expected, "Incomplete or duplicate fits")
    for r in fits:
        match_original(r, original[key(r)], routes)
        verify_row(r, routes)
    for truth, draw, mask, people in product(TRUTH, range(DRAWS), MASKS, VIEWS):
        verify_review(*(by_key[(truth, draw, mask, mode), people] for mode in MODES))
    omissions = rows("omissions")
    verify_omissions(omissions, by_key, routes)
    for name, table in outcomes(fits).items():
        check(rows(name) == formatted(table), name)
    if folder.resolve() == (HERE/"outputs").resolve():
        check(manifest(folder) == (HERE/"checksums.sha256").read_text(), "Output digests")
    print(f"Verified {len(fits)//2} pairs of fits, {len(routes)} histories, scores against the archive,"
          f" marker selections, uncertainty, {len(omissions)} changed omissions and paired counts.")
    if replay is not None:
        check(manifest(folder) == manifest(replay), "Tables differ on replay")
        print(f"All {len(TABLES)} tables agree byte for byte.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--outputs", type=Path, default=HERE/"outputs")
    parser.add_argument("--replay", type=Path)
    args = parser.parse_args()
    verify(args.outputs, args.replay)

"""Check the synthetic pilot records offline or compare with a reversed execution."""
import argparse
from hashlib import sha256
from itertools import product
from math import isfinite
from pathlib import Path
import re

from analysis import (DESIGN, DRAWS, EXTRA, HERE, MASKS, MODES, SEED, TRUTH, contrast,
                      decisions, inputs, read, summarize)

TABLES = ("environment", "inputs", "models", "fits", "summary", "decisions")


def check(value, message):
    if not value:
        raise ValueError(message)


def manifest(folder):
    return "".join(f"{sha256((folder/(k+'.tsv')).read_bytes()).hexdigest()}  {k}.tsv\n" for k in TABLES)


def formatted(rows):
    return [{k: str(v) for k, v in row.items()} for row in rows]


def verify(folder, repeat=None):
    def rows(name):
        return read(folder / (name + ".tsv"))

    check(rows("inputs") == list(inputs()), "Code or protocol changed")
    env, = rows("environment")
    check(env["design"] == DESIGN and env["generator"] == "PCG64"
          and int(env["seed"]) == SEED, "Design and seeds")
    models = rows("models")
    routes = {m["name"]: m["bd"] for m in models}
    check(len(models) == len(routes) == 15 and set(TRUTH.values()) <= routes.keys()
          and tuple(routes)[-3:] == EXTRA, "History inventory")
    shared = {"B>A", "B>C", "D>C", "U>A"}
    additional = dict(brothers={"G>D", "G>U", "H>D", "H>U"}, son={"D>U"}, father={"U>D"})
    for model in models:
        name = model["name"]
        if name in EXTRA:
            check(set(model["edges"].split(",")) == shared | additional[name], name)
        check(model["bd"] in {"grand", "parents", "full", "half"}, "Relationship code")
        if name in TRUTH.values():
            check(model["bd"] == "parents", name)

    fits = rows("fits")
    remaining = set(product(TRUTH, range(DRAWS), MASKS, MODES))
    counts = {}
    for r in fits:
        name, draw, mask, mode = r["truth"], int(r["draw"]), int(r["mask"]), r["markers"]
        remaining.remove((name, draw, mask, mode))
        sites, fewest = int(r["sites"]), int(r["fewest_calls"])
        check(0 <= fewest <= sites <= 22*(512 if mode == "all" else 171), "Marker counts")
        counts[name, draw, mask, mode] = sites
        check(re.fullmatch("[0-9a-f]{64}", r["map_sha256"]), "Map digest")
        if r["status"] == "review_only":
            check(fewest > 0 and all(isfinite(float(r[key])) for key in routes), "Finite fits")
            check(re.fullmatch("[0-9a-f]{64}", r["chromosomes_sha256"]), "Contribution digest")
            check(0 <= int(r["stable_omissions"]) <= 22, "Chromosome omissions")
        else:
            check(r["status"] == "insufficient_data" and not fewest
                  and all(r[key] == "NA" for key in routes), "Missing data")
        check(all(r[key] == value for key, value in contrast(r, routes).items()), "Assessment")
    check(not remaining, "Missing contrasts")
    for name, draw in product(TRUTH, range(DRAWS)):
        for mask in MASKS:
            check(counts[name, draw, mask, "all"] >= counts[name, draw, mask, "tv"], "Marker sets")
        for mode in MODES:
            check(counts[name, draw, 90, mode] >= counts[name, draw, 40, mode], "Mask nesting")
    summary = list(summarize(fits))
    check(formatted(summary) == rows("summary"), "Summary")
    check(formatted(decisions(summary)) == rows("decisions"), "Decision counts")
    if repeat:
        check(manifest(folder) == manifest(repeat), "Tables differ on replay")
    if folder.resolve() == (HERE/"outputs").resolve():
        check(manifest(folder) == (HERE/"checksums.sha256").read_text(), "Recorded output digests")
    print(f"Verified {len(fits)} fits, {len(routes)} histories per fit, {len(summary)} groups and two criteria.")
    if repeat:
        print("All six files agree byte for byte.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outputs", type=Path, default=HERE/"outputs")
    parser.add_argument("--replay", type=Path)
    args = parser.parse_args()
    verify(args.outputs, args.replay)

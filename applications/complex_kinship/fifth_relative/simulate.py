"""Add a single simulated observation column for D's known mother."""

from argparse import ArgumentParser
from pathlib import Path
import platform
import subprocess

import numpy as np

from results import (DESIGN, DRAWS, MASKS, MODES, PARENT, SEED, TRUTH, VIEWS,
                     archive, check, contrast, inputs, match_original, outcomes, save)
from run import N, PEOPLE, candidates, generate, marker_map
from genetic_kinship.experimental import Comparison, Pedigree
from genetic_kinship.reporting import assess


def histories():
    """Apply the independent constraint that H is a distinct parent of D in both views."""
    for original, role in candidates():
        if original.name == "RLR_1":  # Both parents of D are already observed.
            continue
        edges = tuple(("H" if parent == "P5" else parent, child) for parent, child in original.edges)
        extended = Pedigree(original.name, edges + (("H", "D"),))
        yield original, extended, role


def fifth(data, truth, draw):
    """Replay the initial founder draws in the original generator, then use a new stream."""
    prefix = [SEED, list(TRUTH).index(truth), draw]
    old = np.random.Generator(np.random.PCG64(prefix))
    new = np.random.Generator(np.random.PCG64([*prefix, 5]))
    frequency = old.beta(data["ones"] + .5, data["zeros"] + .5)

    def founder():
        return old.random((2, N)) < frequency

    founder()  # B
    second = founder()  # G for brothers, U for father, D otherwise
    if truth in ("brothers", "father"):
        maternal = founder()  # H is the third founder in both cases.
    else:
        # D's second copy came from H. Only one of her copies is sampled per site.
        maternal = np.stack((second[1], new.random(N) < frequency))
    calls = maternal[new.integers(2, size=N), np.arange(N)]
    calls ^= new.random(N) < .005
    return calls, new.random(N)


def observations(data, truth, draw):
    calls, uniform = generate(data, truth, draw)
    mother, retain = fifth(data, truth, draw)
    for mask in MASKS:
        four = np.where(uniform < mask/100, calls, 2).astype(np.uint8)
        same_map = (four < 2).sum(axis=1) >= 2
        extra = np.where(same_map & (retain < mask/100), mother, 2).astype(np.uint8)
        yield mask, (dict(data, calls=four),
                     dict(data, people=PEOPLE+("H",), calls=np.column_stack((four, extra))))


def format_edges(history):
    return ",".join(f"{p}>{c}" for p, c in history.edges)


def measure(comparison, routes, data, truth, draw, mask):
    fits, audit = comparison.fit(data)
    report = assess(fits)
    for mode in MODES:
        fit, view = fits[mode], getattr(report, mode)
        scores = fit.scores()
        record = dict(truth=truth, draw=draw, mask=mask, markers=mode, people=len(data["people"]),
                      sites=fit.sites, fewest_calls=fit.fewest_calls, map_sha256=audit[mode+"_indices_sha256"],
                      status=fit.status)
        record.update({k: repr(scores[k]) if scores else "NA" for k in routes})
        record.update(contrast(record, routes))
        check(record["best"] == (",".join(view.leaders) or "none") and
              record["retained"] == (",".join(view.retained) or "none"), "Inconsistent ranking")
        record.update(ranking=view.status, gap=repr(view.gap) if view.gap is not None else "NA",
                      tested=len(view.tested), stable_omissions=len(view.tested)-len(view.changed_leaders),
                      changed_leaders=",".join(map(str, view.changed_leaders)) or "none",
                      changed_retained=",".join(map(str, view.changed_retained)) or "none",
                      review=report.status, preference=report.preference or "none",
                      different_leaders={True: "yes", False: "no", None: "NA"}[report.different_leaders])
        yield record, view.changes


def run(out, reverse):
    if out.exists():
        raise ValueError("Choose a fresh output directory")
    models = list(histories())
    routes = {h.name: role for h, _, role in models}
    comparisons = [Comparison(people, [m[i] for m in models])
                   for i, people in enumerate((PEOPLE, PEOPLE+("H",)))]
    data, base = marker_map(), archive()
    cases = [(truth, i) for truth in TRUTH for i in range(DRAWS)]
    if reverse:
        cases.reverse()
    rows, omissions = [], []
    for truth, draw in cases:
        for mask, samples in observations(data, truth, draw):
            for comp, sample in zip(comparisons, samples, strict=True):
                for row, changes in measure(comp, routes, sample, truth, draw, mask):
                    match_original(row, base[truth, draw, mask, row["markers"]], routes)
                    rows.append(row)
                    for change in changes:
                        omissions.append(dict(truth=truth, draw=draw, mask=mask, markers=row["markers"],
                                              people=row["people"], omit=change.chromosome,
                                              best=",".join(change.leaders), retained=",".join(change.retained),
                                              gap=repr(change.gap)))

    def order(r):
        return r["truth"], r["draw"], -r["mask"], r["markers"], r["people"], r.get("omit", 0)

    rows.sort(key=order)
    omissions.sort(key=order)
    summaries = outcomes(rows)
    out.mkdir(parents=True)
    save(out/"inputs.tsv", list(inputs()))
    save(out/"environment.tsv", [dict(design=DESIGN, parent=PARENT, python=platform.python_version(),
         numpy=np.__version__, compiler=subprocess.check_output(["g++", "-dumpfullversion", "-dumpversion"],
         text=True).strip(), generator="PCG64", seed=SEED,
         **{f"states_{n}": c.states for n, c in zip(VIEWS, comparisons, strict=True)})])
    save(out/"models.tsv", [dict(name=h.name, bd=role, four=format_edges(h), five=format_edges(g))
                            for h, g, role in models])
    save(out/"fits.tsv", rows)
    save(out/"omissions.tsv", omissions)
    for name, table in summaries.items():
        save(out/(name+".tsv"), table)
    print(f"{len(cases)} families, {len(rows)} fits, {len(routes)} histories per fit")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--reverse", action="store_true")
    args = parser.parse_args()
    run(args.out, args.reverse)

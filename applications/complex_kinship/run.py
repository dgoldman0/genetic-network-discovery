"""Generate artificial families and compare the same observations on two sets of histories."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import platform
import subprocess
import sys

import numpy as np

from analysis import (DESIGN, DRAWS, EXTRA, MASKS, MODES, ROOT, SEED, TRUTH,
                      contrast, decisions, inputs, leaders, save, summarize)

sys.path.insert(0, str(ROOT))
from genetic_kinship import pathmodel
from genetic_kinship.experimental import Comparison, Pedigree

PEOPLE = tuple("ABCD")
SITES = 512
N = SITES * 22


def candidates():
    """All simple orientations plus three proposals with repeated ancestors."""
    def label(i):
        return PEOPLE[i] if i < 4 else f"P{i}"
    for h in pathmodel.paths(4):
        edges = [(label(p), label(x)) for x, pp in h.pedigree for p in pp]
        yield Pedigree(h.name, edges), h.route(1)
    base = (("B", "A"), ("B", "C"), ("D", "C"), ("U", "A"))
    yield Pedigree("brothers", base + (("G", "D"), ("H", "D"), ("G", "U"), ("H", "U"))), "parents"
    yield Pedigree("son", base + (("D", "U"),)), "parents"
    yield Pedigree("father", base + (("U", "D"),)), "parents"


def marker_map():
    site = np.tile(np.arange(SITES), 22)
    ones = np.array([6, 12, 20, 28, 34])[site % 5]
    return dict(people=PEOPLE, marker_stage="unspaced", chrom=np.repeat(np.arange(1, 23), SITES),
                cm=site*.25, ones=ones, zeros=40-ones, tv=site % 3 == 0)


def generate(data, truth, draw):
    """Simulate explicit chromosome copies, independent of the fitted state graph."""
    rng = np.random.Generator(np.random.PCG64([SEED, list(TRUTH).index(truth), draw]))
    frequency = rng.beta(data["ones"]+.5, data["zeros"]+.5)

    def founder():
        return rng.random((2, N)) < frequency

    def transmit(parent):
        result = np.empty(N, dtype=bool)
        for i in range(0, N, SITES):
            pos = data["cm"][i:i+SITES] / 100
            cross = np.sort(rng.uniform(0, pos[-1], rng.poisson(pos[-1])))
            source = (rng.integers(2) + np.searchsorted(cross, pos)) % 2
            result[i:i+SITES] = parent[source, i+np.arange(SITES)]
        return result

    def child(p, q):
        return np.stack([transmit(p), transmit(q)])

    b = founder()
    if truth == "brothers":
        g, h = founder(), founder()
        d, u = child(g, h), child(g, h)
    elif truth == "son":
        d = founder()
        u = child(d, founder())
    elif truth == "father":
        u = founder()
        d = child(u, founder())
    elif truth in ("half", "full"):
        d = founder()
        u = d if truth == "full" else founder()
    else:
        raise ValueError(truth)
    a, c = child(b, u), child(b, d)
    calls = np.column_stack([x[rng.integers(2, size=N), np.arange(N)] for x in (a, b, c, d)])
    calls ^= rng.random(calls.shape) < .005
    return calls, rng.random(calls.shape)


def measure(comparison, routes, data, truth, draw):
    calls, uniform = generate(data, truth, draw)
    for mask in MASKS:
        obs = dict(data, calls=np.where(uniform < mask/100, calls, 2).astype(np.uint8))
        results, audit = comparison.fit(obs)
        for mode in MODES:
            fit = results[mode]
            scores = fit.scores()
            row = dict(truth=truth, draw=draw, mask=mask, markers=mode, sites=fit.sites,
                       fewest_calls=fit.fewest_calls, status=fit.status,
                       map_sha256=audit[mode+"_indices_sha256"])
            if scores:
                values = np.stack([fit.contributions[k] for k in routes])
                row["chromosomes_sha256"] = sha256(values.round(10).astype("<f8").tobytes()).hexdigest()
                row["stable_omissions"] = sum(leaders(fit.scores(c)) == fit.top for c in range(1, 23))
            else:
                row.update(chromosomes_sha256="NA", stable_omissions="NA")
            row.update({k: f"{scores[k]:.10f}" if scores else "NA" for k in routes})
            row.update(contrast(row, routes))
            if scores and (row["best"].split(",") != fit.top or row["retained"].split(",") != fit.retained):
                raise ValueError("Rounded scores changed the assessment")
            yield row


def run(out, reverse=False):
    if out.exists():
        raise ValueError("Choose a fresh output directory")
    models = list(candidates())
    routes = {h.name: route for h, route in models}
    if len(routes) != 15 or tuple(routes)[-3:] != EXTRA:
        raise ValueError("Changed model set")
    comparison = Comparison(PEOPLE, [h for h, _ in models])
    data = marker_map()
    cases = [(name, i) for name in TRUTH for i in range(DRAWS)]
    if reverse:
        cases.reverse()
    fits = [row for truth, i in cases for row in measure(comparison, routes, data, truth, i)]
    fits.sort(key=lambda r: (r["truth"], r["draw"], -r["mask"], r["markers"]))
    summary = list(summarize(fits))
    out.mkdir(parents=True)
    save(out/"inputs.tsv", list(inputs()))
    save(out/"environment.tsv", [dict(design=DESIGN, python=platform.python_version(),
         numpy=np.__version__, compiler=subprocess.check_output(["g++", "-dumpfullversion", "-dumpversion"],
         text=True).strip(), generator="PCG64", seed=SEED, joint_states=comparison.states)])
    save(out/"models.tsv", [dict(name=h.name, bd=route,
         edges=",".join(f"{p}>{x}" for p, x in h.edges)) for h, route in models])
    save(out/"fits.tsv", fits)
    save(out/"summary.tsv", summary)
    save(out/"decisions.tsv", list(decisions(summary)))
    print(f"{len(cases)} families, {len(fits)} fits of {len(routes)} models, {comparison.states} states")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--reverse", action="store_true")
    params = parser.parse_args()
    run(params.out, params.reverse)

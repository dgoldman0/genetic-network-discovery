"""Matched background comparisons on supplied data."""
from collections import defaultdict
import hashlib
from pathlib import Path
import tempfile

import numpy as np

from .adaptive import apply_quality, cross_fit
from .background_measures import CAP, SEED, measure, plan
from .background_peers import LIMIT, compile_peers, select
from .background_reads import FIELDS, describe, load_counts
from .gpu import counter
from .panels import ROOT, digest, load_panel, moments, read, write
from .regional import compiler, regional_fit
from .stability_rules import DRAWS, MAJORITY

def pair(x, y):
    return tuple(sorted((x, y)))


def key(row):
    return pair(row["id1"], row["id2"])


BASE = ("study id1 id2 route trigger original flag mismatch mismatch_tv total_cm longest_cm joint "
        "passes votes retained_cm").split()
METRICS = ("peers spans joint stable total_cm longest_cm retained_cm mismatch mismatch_tv").split()
RANKS = ("peers ge rank exceptional").split()
ARMS = ("matched", "coverage", "inferred")
PAIR = (BASE + ["peer_"+v for v in METRICS[1:]] +
        [a+"_"+v for a in ARMS for v in RANKS] + ["support", "automatic", "read_sites", "groups"])
AUDIT = ("study id1 id2 arm indices").split()
DONOR = "study index id1 id2 total_cm longest_cm joint votes retained_cm mismatch mismatch_tv".split()
BLOCK = {"known", "prior_segment", "prior_genome"}


def classify(n, ge, votes):
    if not 0 <= ge <= n:
        raise ValueError("Invalid exceedance count")
    return dict(peers=n, ge=ge, rank=round((1+ge)/(1+n), 8) if n >= 6 else "NA",
                exceptional=int(votes >= MAJORITY and n >= 19 and 20*(1+ge) <= 1+n))


def values(data, records, sums):
    """The same arrays supply the reference and every focal observation."""
    size = len(data["i"])
    q = np.fromiter(records, np.int32)
    fields = {}
    for label in ("total", "longest", "joint", "votes", "retained"):
        v = np.full(size, -1, np.int64)
        v[q] = [r[label] for r in records.values()]
        fields[label] = v
    i, j = data["i"], data["j"]
    counts = sums.sum(axis=0, dtype=float)[:, :, i, j]
    mis = counts[:, 1]/counts[:, 0]
    return dict(spans=(fields["total"] > 0), joint=fields["joint"], stable=fields["votes"] >= MAJORITY,
                total_cm=fields["total"]/100, longest_cm=fields["longest"]/100,
                retained_cm=fields["retained"]/(100*DRAWS), mismatch=mis[0], mismatch_tv=mis[1])


def stats(values, indices):
    n = len(indices)
    output = dict(peers=n)
    for k, v in values.items():
        x = v[indices]
        if k in ("spans", "joint", "stable"):
            output[k] = int(x.sum())
        else:
            output[k] = round(float(x.mean()), 8) if n else "NA"
    return output


def observation(values, k):
    return {v: round(float(values[v][k]), 8) for v in METRICS[4:]}


def case_ids(name, p, data, k):
    a, b = (p.rows[data[x][k]]["genetic_id"] for x in ("i", "j"))
    return dict(study=name, id1=a, id2=b)


def exclusions(p, data, checks, exclude):
    """Hold out edges only. Their endpoints have no privileged membership status."""
    skip = ({key(r) for r in checks if BLOCK.intersection(r["groups"].split(","))} if checks
            else {key(r) for r in read(exclude)} if exclude else set())
    blocked = np.zeros(len(data["i"]), bool)
    lookup = {r["genetic_id"]: i for i, r in enumerate(p.rows)}
    for a, b in skip:
        if a == b or a not in lookup or b not in lookup:
            raise ValueError("Expected distinct primary IDs for reference exclusions")
        i, j = sorted((lookup[a], lookup[b]))
        start, end = np.searchsorted(data["i"], (i, i+1))
        k = start+np.searchsorted(data["j"][start:end], j)
        if k < end and data["j"][k] == j:
            blocked[k] = True
    return blocked


def summary(name, group, rows, possible, scored, complete):
    routed = [r for r in rows if r["route"]]
    stable = [r for r in routed if r["votes"] >= MAJORITY]
    both = [r for r in stable if min(r["matched_peers"], r["coverage_peers"]) >= 19]
    def count(subset, arm="matched"):
        return sum(r[arm+"_exceptional"] for r in subset)
    return dict(study=name, group=group, possible=possible, unscored=possible-scored, scored=scored,
                inspected=len(rows), flags=sum(r["flag"] for r in rows),
                old_stable=sum(r["flag"] and r["votes"] >= MAJORITY for r in rows),
                direct_stable=sum(r["votes"] >= MAJORITY for r in rows) if complete else "NA",
                direct_resolved=sum(r["matched_peers"] >= 19 for r in rows) if complete else "NA",
                direct_exceptional=count(rows) if complete else "NA",
                routed=len(routed), insufficient=sum(r["matched_peers"] < 6 for r in routed),
                limited=sum(6 <= r["matched_peers"] < 19 for r in routed),
                resolved=sum(r["matched_peers"] >= 19 for r in routed),
                stable=len(stable), stable_resolved=sum(r["matched_peers"] >= 19 for r in stable),
                automatic=count(stable), added=sum(r["automatic"] and not r["flag"] for r in rows),
                coverage=count(stable, "coverage"), inferred=count(stable, "inferred"),
                both=len(both), both_matched=count(both), both_coverage=count(both, "coverage"),
                matched_only=sum(r["matched_exceptional"] > r["coverage_exceptional"] for r in both),
                coverage_only=sum(r["matched_exceptional"] < r["coverage_exceptional"] for r in both),
                no_peer_joint=sum(r["peer_joint"] == 0 for r in both),
                no_peer_stable=sum(r["peer_stable"] == 0 for r in both))


def compare_backgrounds(name, rows, arrays, rates):
    """Equal weight per routed stable pair on the same support in both arms."""
    contrast = []
    for minimum in (6, 19):
        use = [t for t, r in enumerate(rows) if r["route"] and r["votes"] >= MAJORITY and
               min(r["matched_peers"], r["coverage_peers"]) >= minimum]
        for arm, arr in zip(ARMS[:2], arrays[:2], strict=True):
            sets = [arr[t][arr[t] >= 0] for t in use]
            row = dict(study=name, minimum=minimum, arm=arm, pairs=len(use),
                       without_stable=sum(not rates["stable"][ix].any() for ix in sets),
                       without_equal=sum(rows[t][arm+"_ge"] == 0 for t in use))
            for field, values in rates.items():
                means = [float(values[ix].mean()) for ix in sets]
                row[field] = round(sum(means)/len(means), 8) if means else "NA"
            contrast.append(row)
    return contrast


def public_data(args):
    p = load_panel(args.roster, args.archive, args.snp)
    with counter(args.count_backend, args.gpu_memory_mib) as device:
        sums = moments(p, args.cache/"panel"/(p.fingerprint()+".moments.npz"), counter=device)
        result = cross_fit(sums, cache=getattr(args, "fit_cache", None), panel_key=p.fingerprint())
        apply_quality(result, p.rows)
        if not np.any(np.triu(result.reason == 0, 1)):
            empty = np.empty(0, np.int64)
            data = dict(i=empty, j=empty, z=np.empty((2, 0)), trigger=np.zeros(0, bool))
            return (p, result, data, plan(p, data), {}, []), sums
        with tempfile.TemporaryDirectory() as tmp:
            data, _ = regional_fit(p, sums, result, compiler(tmp), counter=device,
                                   batch_size=args.pair_batch_size,
                                   retain=lambda d: np.logical_or.reduce(plan(p, d)))
    masks = plan(p, data)
    records = measure("panel", p, result, data, masks, args.workers, args.cache)
    return (p, result, data, masks, records, []), sums


def analyze(name, args, counts, func, tables):
    context, sums = public_data(args)
    p, result, data, masks, records, checks = context
    sample, route, diagnostic = masks
    targets = np.flatnonzero(route | diagnostic)
    blocked = exclusions(p, data, checks, args.exclude)
    arrays, family, usable = select(func, targets, sample, blocked, records, result, data)
    rates = values(data, records, sums)
    ids = [r["genetic_id"] for r in p.rows]
    tables["families"].extend(dict(study=name, genetic_id=person, family=int(f))
                              for person, f in zip(ids, family, strict=True))
    tables["inputs"].extend(dict(study=name, **r) for r in p.sources)
    for path in ([args.exclude] if args.exclude else []):
        tables["inputs"].append(dict(study=name, input_id=path.name, size_bytes=path.stat().st_size,
                                     sha256=digest(path)))
    retained = np.full(len(sample), -1, dtype=np.int64)
    for k, record in records.items():
        retained[k] = record["retained"]
    pool = np.flatnonzero(usable & ~blocked)
    tables["reference"].append(dict(study=name, families=len(set(family)), measured=len(records),
                                    sampled=int(sample.sum()), excluded=int((sample & blocked).sum()),
                                    inferred_pool=int(usable.sum()), held_out=int((usable & blocked).sum()),
                                    **stats(rates, pool), **{a+"_sha256": hashlib.sha256(
                                        arr.astype("<i4").tobytes()).hexdigest()
                                        for a, arr in zip(ARMS, arrays, strict=True)}))
    rows, donors = [], set()
    for t, k in enumerate(targets):
        rec = records[k]
        base = case_ids(name, p, data, k)
        r = dict(**base, route=int(route[k]), trigger=int(data["trigger"][k]), original=rec["original"],
                 flag=int(data["trigger"][k] and rec["original"] in ("segment", "genome")),
                 joint=rec["joint"], passes=rec["passes"], votes=rec["votes"],
                 intervals=rec["intervals"], **observation(rates, k))
        for arm, matrix in zip(ARMS, arrays, strict=True):
            peers = matrix[t][matrix[t] >= 0]
            ge = int(np.count_nonzero(retained[peers] >= rec["retained"]))
            rank = classify(len(peers), ge, rec["votes"])
            r.update({arm+"_"+label: val for label, val in rank.items()})
            if arm == "matched":
                r.update({"peer_"+v: x for v, x in stats(rates, peers).items() if v != "peers"})
            if rec["joint"]:
                tables["audit"].append(dict(**base, arm=arm,
                                             indices=",".join(map(str, peers)) or "none"))
                donors.update(peers)
        n = r["matched_peers"]
        r["support"] = "insufficient" if n < 6 else "limited" if n < 19 else "resolved"
        r["automatic"] = r["route"]*r["matched_exceptional"]
        extra = describe(counts, base, rec["intervals"])
        tables["reads"].extend(extra)
        r["read_sites"] = extra[0]["sites"] if extra else "NA"
        rows.append(r)
    for k in sorted(donors):
        tables["donors"].append(dict(**case_ids(name, p, data, k), index=k, joint=records[k]["joint"],
                                     votes=records[k]["votes"], **observation(rates, k)))
    tables["contrast"].extend(compare_backgrounds(name, rows, arrays, rates))

    for r in rows:
        r["groups"] = "all"
        del r["intervals"]
    tables["pairs"].extend(rows)
    possible = len(p.rows)*(len(p.rows)-1)//2
    results = [summary(name, "all", rows, possible, len(sample), len(rows) == len(sample))]
    tables["summary"].extend(results)
    print(name, "routed, stable, resolved stable, automatic",
          *(results[0][k] for k in ("routed", "stable", "stable_resolved", "automatic")), flush=True)


def run(args):
    folder = args.out
    if not args.replay and folder.exists() and any(folder.iterdir()):
        raise ValueError("Use a new output directory or --replay to compare an existing result")
    tables = defaultdict(list)
    counts = load_counts(args.counts, args.snp) if args.counts else None
    for path in [ROOT/"implementation.tsv"] + ([args.counts] if args.counts else []):
        label = path.name
        tables["inputs"].append(dict(study="shared", input_id=label,
                                     size_bytes=path.stat().st_size, sha256=digest(path)))
    tables["method"].append(dict(version=1, sample_limit=CAP, pcg64_seed=SEED, max_peers=LIMIT,
                                 min_overlap=.5, min_ratio=.5, route_all=1.5, route_tv=.5,
                                 draws=DRAWS, min_votes=MAJORITY, min_peers=6, tail_peers=19,
                                 tail=.05, match_sha256=digest(ROOT/"background_peers.cpp"),
                                 selection_sha256=digest(ROOT/"marker_priority.c")))
    func = compile_peers()
    analyze("panel", args, counts, func, tables)
    if counts and not tables["reads"]:
        print("No tested pair has both read profiles.", flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        for name, fields in dict(inputs=None, families=None, reference=None, pairs=PAIR, summary=None,
                                 audit=AUDIT, donors=DONOR, reads=FIELDS, contrast=None, method=None).items():
            path = folder/f"{name}.tsv"
            destination = Path(tmp)/path.name if args.replay else path
            write(destination, tables[name], fields)
            if args.replay:
                if digest(path) != digest(destination):
                    raise ValueError(f"Replay mismatch in {path.name}")
                print(path.name, "identical", flush=True)

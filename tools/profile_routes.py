"""Retraverse private entries on measured public links without opening any genotypes."""
from __future__ import annotations

from collections import defaultdict
from functools import lru_cache
from itertools import combinations

import numpy as np

from genetic_network.chronology import calendar, read_dates
from genetic_network.model import Panel, Span, decode, number, require
from genetic_network.pedigrees.chains import arm
from genetic_network.pedigrees.search import Layer
from genetic_network.pedigrees.validation import TIERS
from .profile_inputs import fingerprint, read, record, span
from .prescreen_global import file_sha256, write_tsv

PATH = ("profile mode view rule seed origin target both new multi path chrom start_bp end_bp "
        "start_cm end_cm refs weakest_validation").split()


def mapped_edges(layer, coordinates):
    # Links from different sources may have different genetic maps. Project
    # physical endpoints onto a single map before intersecting intervals.
    with np.load(coordinates) as z:
        c, bp, cm = z["chrom"], z["bp"], z["cm"]
    maps = {k: (bp[c == k], cm[c == k]) for k in np.unique(c)}
    edges = defaultdict(list)
    for (a, b), links in layer.links.items():
        if b not in layer.adj[a]:
            continue
        for link in links:
            s = link.span
            if s.chrom not in maps:
                continue
            lo, hi = np.interp([s.start_bp, s.end_bp], *maps[s.chrom])
            lo, hi = number(f"{lo:.8f}"), number(f"{hi:.8f}")
            if hi - lo < layer.panel.minimum:
                continue
            interval = Span(s.chrom, s.start_bp, s.end_bp, lo, hi)
            for u, v in ((a, b), (b, a)):
                edges[u, s.chrom].append((v, interval, link.ref, arm(layer, u, v, 3)[-1]))
    return edges


def continuations(layer, times, edges, origin, window):
    """Keep joint birth-year support and mean-date order as separate tests."""
    years = times[origin]
    options = ((years.first, years.last),) if years else ()
    stack = [((origin,), window, (), True, options)]
    best, multi = {}, set()
    while stack:
        path, current, refs, ordered, options = stack.pop()
        u = path[-1]
        for v, link, ref, gaps in edges.get((u, window.chrom), ()):
            if v in path:
                continue
            common = current.intersect(link, layer.panel.minimum)
            if not common:
                continue
            earlier = ordered and layer.panel.years[v] <= layer.panel.years[u]
            t = times[v]
            allowed = {(max(t.first, x+i), min(t.last, y+j)) for x, y in options for i, j in gaps
                       if t and max(t.first, x+i) <= min(t.last, y+j)}
            if not (allowed or earlier):
                continue
            chain, evidence = path + (v,), refs + (ref,)
            stack.append((chain, common, evidence, earlier, allowed))
            tier = layer.validation.annotate(chain)["weakest_validation"] if layer.validation else "NA"
            priority = (len(chain), -common.length, -TIERS.index(tier) if tier in TIERS else 1,
                        chain, evidence)
            for rule, ok in (("calendar", allowed), ("mean", earlier)):
                if not ok:
                    continue
                key = rule, v
                if len(chain) > 2:
                    multi.add(key)
                if key not in best or priority < best[key][0]:
                    best[key] = priority, common, tier
    result = []
    for (rule, target), (priority, s, tier) in sorted(best.items()):
        result.append(dict(rule=rule, target=target, multi=int((rule, target) in multi),
                           path=">".join(priority[-2]), refs=",".join(priority[-1]),
                           weakest_validation=tier, chrom=s.chrom, start_bp=s.start_bp, end_bp=s.end_bp,
                           start_cm=s.start_cm, end_cm=s.end_cm))
    return result


def shared(entries, minimum):
    groups = defaultdict(list)
    for r in entries:
        groups[r["person"], int(r["chrom"])].append(r)
    for (who, c), rows in sorted(groups.items()):
        for a, b in combinations(rows, 2):
            if a["profile"] == b["profile"]:
                continue
            s = span(a).intersect(span(b), minimum)
            if s:
                yield dict(person=who, chrom=c, start_bp=s.start_bp, end_bp=s.end_bp,
                           start_cm=s.start_cm, end_cm=s.end_cm, same_subject=int(a["subject"] == b["subject"]),
                           **{k + side: item[k] for item, side in ((a, "_a"), (b, "_b"))
                              for k in ("profile", "kind", "mode", "seed")})


def routes(args, reference, entries, out):
    panel = Panel.read(args.panel)
    require(panel.build == reference["build"], "Different genome build")
    historical = {r["genetic_id"] for r in read(args.prepared / "panel.tsv", "genetic_id")}
    require(historical <= panel.people.keys(), "Historical IDs absent from panel, realign before traversal")
    records = [decode(x) for x in args.evidence.read_text(encoding="utf8").splitlines()] if args.evidence else []
    layer = Layer(panel, records, validation=args.validation, min_validation=args.min_validation)
    times, _ = calendar(panel.people, layer.births, read_dates(args.dates), panel.digest)
    edges = mapped_edges(layer, args.prepared / "coordinates.npz")
    find = lru_cache(maxsize=4096)(lambda origin, window: continuations(layer, times, edges, origin, window))
    out.mkdir(exist_ok=True)
    active = [r for r in entries if int(r["kept"]) and r["person"] in layer.people]
    grouped = defaultdict(list)
    for row in active:
        for view in row["views"].split(","):
            grouped[row["profile"], row["mode"], view].append(row)
    paths = []
    for (profile, mode, view), hits in sorted(grouped.items()):
        direct = {(r["seed"], r["person"]) for r in hits}
        people = {r["person"] for r in hits}
        for r in hits:
            for item in find(r["person"], span(r)):
                paths.append(dict(profile=profile, mode=mode, view=view, seed=r["seed"], origin=r["person"],
                                  both=int((r["seed"], item["target"]) in direct),
                                  new=int(item["target"] not in people), **item))
    write_tsv(out / "paths.tsv", paths, PATH)
    write_tsv(out / "shared.tsv", list(shared(active, panel.minimum)),
              ("person chrom start_bp end_bp start_cm end_cm same_subject "
               "profile_a kind_a mode_a seed_a profile_b kind_b mode_b seed_b").split())
    record(out, "routes", release=panel.digest, reference=fingerprint(reference),
           evidence=file_sha256(args.evidence) if args.evidence else None,
           validation=layer.validation.digest if layer.validation else None,
           minimum_tier=args.min_validation, dates=file_sha256(args.dates) if args.dates else None,
           entries=file_sha256(args.scan / "entries.tsv"), active_entries=len(active),
           extra_graph_people=len(panel.people) - len(historical), paths=len(paths))

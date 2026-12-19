"""Compare participant reach with reassignment of complete sets of entries within matched blocks."""
from collections import defaultdict
from copy import copy
import csv
from dataclasses import replace
from decimal import Decimal
from random import Random
from statistics import mean

from .engine import routes
from .journal import snapshot
from .model import number, require

MINIMA = ("4", "5", "6", "7", "8", "10", "12")


def blocks_from(path):
    groups = defaultdict(list)
    with path.open(encoding="utf8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        require(reader.fieldnames == ["block","person"], "Expected block and person columns")
        for r in reader:
            require(None not in r and r["block"] and r["person"], "Incomplete block membership")
            groups[r["block"]].append(r["person"])
    return [sorted(g) for _,g in sorted(groups.items())]


def calibrate(panel, blocks, *, state=None, minima=MINIMA, draws=9999, seed=1348):
    """Use actual links and dates, retaining each participant's longest continuous overlap."""
    require(type(draws) is int and draws>0 and type(seed) is int, "Invalid permutation settings")
    levels = sorted(set(map(number,minima)))
    require(levels and levels[0]>=panel.minimum, "Use overlap lengths at or above the panel minimum")
    members = [i for group in blocks for i in group]
    require(blocks and all(blocks) and len(members)==len(set(members)) and
            set(members)<=panel.people.keys()-panel.reserved, "Repeated, missing or ineligible block member")
    pending, decisions = snapshot(state,panel)
    current = [e for e in panel.entries if e.origin not in panel.reserved and e.span.length>=panel.minimum]
    require(current and {e.origin for e in current}<=set(members), "Cover all active entry origins")
    entries = defaultdict(list)
    for e in current:
        entries[e.origin].append(e)
    bit = {p:1<<i for i,p in enumerate(sorted(panel.modern))}
    masks = {m:{} for m in levels}
    best = defaultdict(lambda:Decimal(0))
    counterfactual = copy(panel)
    for group in blocks:
        for origin in group:
            for assigned in group:
                counterfactual.entries = [replace(e,origin=assigned) for e in entries[origin]]
                hits = dict.fromkeys(levels,0)
                for route in routes(counterfactual,decisions,all_entries=True):
                    if not route.references:
                        continue
                    a,b = route.entry.a,route.entry.b
                    length = route.span.length
                    if origin==assigned:
                        for p in (a,b):
                            best[p] = max(best[p],length)
                    for m in levels:
                        if length<m:
                            break
                        hits[m] |= bit[a]|bit[b]
                for m in levels:
                    masks[m][origin,assigned] = hits[m]
    rng = Random(seed)
    counts = defaultdict(list)
    for _ in range(draws):
        order = []
        for group in blocks:
            shuffled = list(group)
            rng.shuffle(shuffled)
            order.extend(zip(group,shuffled))
        for m in levels:
            value = 0
            for key in order:
                value |= masks[m][key]
            counts[m].append(value.bit_count())
    report = []
    for m in levels:
        obs = sum(x>=m for x in best.values())
        null = sorted(counts[m])
        upper = sum(x>=obs for x in null)
        report.append(dict(minimum_cm=str(m),participants=obs,draws=draws,expected=f"{mean(null):.4f}",
                           p025=null[(draws-1)//40],p975=null[(39*draws-1)//40],as_large=upper,
                           upper_tail=f"{(1+upper)/(1+draws):.4f}"))
    movable = sum(len(entries[k]) for g in blocks if len(g)>1 for k in g)
    summary = dict(panel=panel.name,release=panel.digest,mode="calibrate",seed=seed,draws=draws,
                   registered=len(panel.modern),entries=len(current),movable_entries=movable,
                   blocks=len(blocks),completed=len(decisions),open_requests=len(pending))
    maxima = [dict(participant=p,longest_cm=str(best[p])) for p in sorted(panel.modern)]
    membership = [dict(block=str(i).zfill(len(str(len(blocks)))),person=p)
                  for i,g in enumerate(blocks,1) for p in g]
    return {"summary":([summary],None),"sensitivity":(report,None),
            "participants":(maxima,None),"blocks":(membership,None)}

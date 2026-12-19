"""Compare start-specific discovery with previously measured historical networks."""
from collections import Counter, defaultdict
from itertools import pairwise
from pathlib import Path
from tempfile import TemporaryDirectory

from genetic_network.automation import advance
from genetic_network.engine import routes
from genetic_network.journal import transaction
from genetic_network.model import Span, require
from genetic_network.observations import pair_key
from genetic_network.placement import placements
from genetic_network.workflow import SPAN, save

from .prepare import STARTS


def findings(panel, decisions, person):
    """Record one destination and surviving interval per historical entry and seed."""
    return {(r.entry.seed, r.entry.origin, r.last, r.span):r for r in routes(panel, decisions, person)
            if r.references}


def coverage(tmp, folder, panel, original, expansion):
    surveys = {}
    for key in ("ROQ4", "all"):
        with transaction(tmp/(key+".sqlite"), panel) as journal:
            _, surveys[key] = journal.load()

    pairs = {pair_key(p):p for p in panel.candidates.values()}
    entered = {who for e in panel.entries for who in (e.a,e.b)}
    require(panel.modern == original.modern and set(panel.entries) ==
            {e for e in original.entries if e.origin in panel.people}, "Modern register changed")
    extended, reached, measured = defaultdict(set), defaultdict(dict), Counter()
    pooled = {}
    checked = 0
    for person in sorted(panel.modern):
        reference = findings(original, {}, person)
        by_mode = {key:findings(panel, d, person) for key,d in surveys.items()}
        require(by_mode["all"].keys() == reference.keys(), "Different full-network placement")
        by_mode["separate"] = {}
        if person in entered:
            with TemporaryDirectory(dir=tmp) as work:
                state = Path(work)/"new.sqlite"
                result = advance(panel, state=state, observations=tmp/"files", person=person,
                                 limit=6, rounds=80)
                require(result["summary"][0][0]["stop"] == "exhausted", "Unfinished placement")
                checked += bool(result["attempts"][0])
                measured.update(row["file"] for row in result["attempts"][0])
                with transaction(state,panel) as journal:
                    _, decisions = journal.load()
                for request, result in decisions.items():
                    require(surveys["all"][request] == result, "Inconsistent pair survey")
                    pooled[request] = result
                by_mode["separate"] = findings(panel, decisions, person)
        for key, hits in by_mode.items():
            require(hits.keys() <= reference.keys(), "Unrecognized placement")
            if hits:
                extended[key].add(person)
                reached[key].update(hits)
    # Reuse only previously selected results. Do not issue any additional requests.
    early = {r["request"]:surveys["ROQ4"][r["request"]] for r in expansion if r["round"] <= 10}
    require(len(measured) == len(pooled) == len(early) == 60, "Unequal comparison")
    surveys.update(pooled=pooled, first_ten=early)
    for key in ("pooled","first_ten"):
        for person in sorted(entered):
            hits = findings(panel,surveys[key],person)
            require(hits.keys() <= reached["all"].keys(), "Unexpected placement")
            if hits:
                extended[key].add(person)
                reached[key].update(hits)
    require(reached["separate"].keys() <= reached["pooled"].keys(), "Lost a placed interval")
    save(folder/"equal_pairs.tsv", [
        dict(mode=mode, request=k, origin=panel.candidates[k].origin, target=panel.candidates[k].target,
             outcome=surveys[mode][k].result)
        for mode in ("pooled","first_ten") for k in surveys[mode]])
    summary = []
    for mode in ("separate","pooled","first_ten","ROQ4","all"):
        hits = reached[mode]
        partners = {tuple(sorted((r.entry.a,r.entry.b))) for r in hits.values()}
        steps = {tuple(sorted(ab)) for r in hits.values() for ab in pairwise(r.people)}
        other = [r for r in hits.values() if not {r.entry.a,r.entry.b}.intersection(STARTS)]
        data = pooled if mode == "separate" else surveys[mode]
        samples = {who for key in data for who in pair_key(panel.candidates[key])}
        summary.append(dict(mode=mode, registered=len(panel.modern), with_entry=len(entered),
                            starts_requesting=checked if mode == "separate" else 0,
                            pair_requests=sum(measured.values()) if mode == "separate" else len(surveys[mode]),
                            distinct_pairs=len(data), historical_samples=len(samples),
                            supported_pairs=sum(bool(d.links) for d in data.values()),
                            participants=len(extended[mode]), modern_pairs=len(partners), intervals=len(hits),
                            historical_pairs=len(steps), intervals_excluding_examples=len(other)))
    save(folder/"coverage.tsv",summary)
    for mode in ("ROQ4","all"):
        result = placements(panel,state=tmp/(mode+".sqlite"))
        found = {(r["seed"],r["origin"],r["destination"],Span.parse([r[k] for k in SPAN]))
                 for r in result["intervals"][0]}
        people = {r["participant"] for r in result["participants"][0] if r["intervals"]}
        require(len(found) == len(result["intervals"][0]) and found == reached[mode].keys()
                and people == extended[mode], "Shared readback differs from individual placement")
    windows = Counter()
    for r in reached["all"].values():
        if len(r.references) != 1:
            continue
        p = pairs[tuple(sorted(r.people))]
        direction = "as_nominated" if p.origin == r.entry.origin else "reverse_equal_date"
        require(direction == "as_nominated" or panel.years[p.origin] == panel.years[p.target],
                "Unexpected date reversal")
        if p.span.chrom != r.entry.span.chrom:
            reason = "different_chromosome"
        elif p.span.intersect(r.entry.span, panel.minimum) is None:
            reason = "insufficient_overlap"
        else:
            reason = "overlap"
        windows[direction,reason] += 1
    save(folder/"first_steps.tsv", [
        dict(direction=d, window=k, intervals=windows[d,k])
        for d in ("as_nominated","reverse_equal_date")
        for k in ("overlap","different_chromosome","insufficient_overlap")])

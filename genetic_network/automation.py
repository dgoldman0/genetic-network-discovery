"""Advance through batches of complete, release-bound observations on disk."""
from collections import Counter, defaultdict
from pathlib import Path

from .engine import DEFAULT_PEER_THRESHOLD
from .journal import transaction
from .model import require
from .observations import check_previous, filename, identity, pair_key
from .review import PROTOCOL, protocol_for
from .workflow import TASK, available, issue, select, tables

PAIR = "file scope release protocol build a a_assay b b_assay requests".split()
SAMPLE = "person assay build pairs".split()
ATTEMPT = ["round", "file", *TASK, "outcome", "sha256"]
COUNTS = ("round selected returned pass fail sparse no_tract missing "
          "people_before people_after eligible_after").split()


def pending_work(panel, pending, *, protocol=PROTOCOL):
    """A common preparation list for every outstanding request in this register."""
    jobs, samples = {}, Counter()
    for key in pending:
        p = panel.candidates[key]
        name = filename(panel, p, protocol=protocol)
        if name not in jobs:
            jobs[name] = dict(file=name, **identity(panel, p, protocol=protocol), requests=[])
            samples.update(pair_key(p))
        jobs[name]["requests"].append(key)
    pairs = [dict(j, requests=",".join(j["requests"])) for j in jobs.values()]
    people = [dict(person=k, assay=panel.people[k]["assay"], build=panel.build, pairs=n)
              for k,n in sorted(samples.items())]
    return {"pairs": (pairs, PAIR), "samples": (people, SAMPLE)}


def collect(panel, journal, folder, queue, pending, decisions, cycle, *, protocol=PROTOCOL):
    """Reveal at most the selected pairs and keep missing work open."""
    tasks, previous = defaultdict(list), defaultdict(list)
    for key, verdict in decisions.items():
        if not verdict.whole_pair:
            previous[pair_key(panel.candidates[key])].append(verdict)
    for key in pending:
        tasks[pair_key(panel.candidates[key])].append(key)
    records = []
    for row in queue:
        p = panel.candidates[row["request"]]
        pair = pair_key(p)
        name = filename(panel, p, protocol=protocol)
        result = dict(row, round=cycle, file=name, outcome="missing", sha256="none")
        records.append(result)
        try:
            text = (folder/name).read_bytes().decode("utf-8")
        except FileNotFoundError:
            # A disappeared provider is an error. An absent pair is outstanding.
            require(folder.is_dir(), "Observation directory is unavailable")
            continue
        # This may also answer windows issued earlier by the other search mode.
        for key in tasks[pair]:
            decisions[key] = journal.receive_observation(key, text)
            pending.remove(key)
        verdict = decisions[p.request]
        if pair in previous:
            check_previous(previous[pair], verdict)
        result.update(outcome=verdict.result, sha256=verdict.evidence["source_sha256"])
    return records


def advance(panel, *, observations, state, rounds=1, root=None, person=None, limit=6, returns=(),
            reserved=None, min_tract_cm=None, peer_threshold=DEFAULT_PEER_THRESHOLD):
    """Commit each completed batch so the next invocation can resume at its frontier."""
    require(state is not None and str(state) != ":memory:", "Automatic review needs a persistent register")
    require(type(rounds) is int and rounds > 0, "Choose a positive number of rounds")
    protocol = protocol_for(min_tract_cm)
    folder = Path(observations)
    require(folder.is_dir(), "Choose an existing observation directory")
    progress, attempts, cache = [], [], {}
    for cycle in range(1, rounds+1):
        with transaction(state, panel, protocol=protocol) as journal:
            if cycle == 1:
                for row in returns:
                    journal.receive(row)
            pending, decisions = journal.load(cache)
            selection = select(panel, pending, decisions, root, person, limit,
                               whole_pairs=True, peer_threshold=peer_threshold)
            reached, candidates, onward, batch = selection
            if reserved is not None:
                require(rounds==1 and not returns and
                        reserved==([c.proposal.request for c in batch],(tuple(pending),tuple(sorted(decisions)))),
                        "Register changed during measurement, reselect before review")
            queue = issue(panel, journal, pending, person, onward, batch, protocol=protocol)
            before = len({r.last for r in reached})
            current = collect(panel, journal, folder, queue, pending, decisions, cycle, protocol=protocol)
            counts = Counter(a["outcome"] for a in current)
            completed = len(current) - counts["missing"]
            if completed:
                reached, candidates, _ = available(panel, decisions, root, person)
            if current:
                attempts.extend(current)
                tally = {k:counts[k] for k in ("pass", "fail", "sparse", "no_tract","missing")}
                progress.append(dict(round=cycle, selected=len(current), returned=completed, **tally,
                                     people_before=before, people_after=len({r.last for r in reached}),
                                     eligible_after=len(candidates)))
            if not candidates:
                stop = "exhausted"
            elif not completed:
                stop = "waiting"
            elif cycle == rounds:
                stop = "budget"
            else:
                continue
            open_queue = [dict(r, status="pending") for r in queue if r["request"] in pending]
            report = tables(panel, pending, decisions, root, person, reached, candidates, open_queue,
                            protocol=protocol)
            report.update(pending_work(panel, pending, protocol=protocol))
            report["rounds"] = (progress, COUNTS)
            report["attempts"] = (attempts, ATTEMPT)
            report["summary"][0][0].update(stop=stop, rounds=len(progress),
                                           returned=sum(p["returned"] for p in progress),
                                           outstanding_pairs=len(report["pairs"][0]))
            return report

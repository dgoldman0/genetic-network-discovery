"""Run a read-only preview or advance a local register of independent checks."""
import csv
from pathlib import Path
from tempfile import TemporaryDirectory

from .engine import DEFAULT_PEER_THRESHOLD, next_targets, opportunities, routes, schedule
from .journal import transaction
from .model import require
from .observations import resolved
from .review import PROTOCOL, protocol_for, protocol_minimum

SPAN = "chrom start_bp end_bp start_cm end_cm".split()
BASIS = "participant partner seed path".split()
TASK = ("request status origin target origin_assay target_assay origin_date target_date "
        "origin_review target_review build protocol source peers onward").split() + SPAN + BASIS + [
            "shared_cm", "own_start"]
PATH = BASIS + ["links", "references"] + SPAN
HISTORY = "request origin target status supported_segments source source_sha256".split()


def save(destination, rows, fields=None):
    with destination.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fields or list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def coords(span):
    return dict(zip(SPAN, span.values() if span else ["none"]*5, strict=True))


def basis(route, person):
    entry = route.entry
    other = (entry.b if person == entry.a else entry.a) if entry else "none"
    return dict(participant=person or "none", partner=other, seed=entry.seed if entry else "none",
                path=">".join(route.people))


def task(panel, c, person, status, *, protocol=PROTOCOL):
    p = c.proposal
    a, b = panel.people[p.origin], panel.people[p.target]
    return dict(request=p.request, status=status, origin=p.origin, target=p.target,
                origin_assay=a["assay"], target_assay=b["assay"], origin_date=a["date"],
                target_date=b["date"], origin_review=a["review"], target_review=b["review"],
                build=panel.build, protocol=protocol, source=p.source,
                peers="unknown" if p.peers is None else p.peers, **coords(p.span),
                **basis(c.route, person), shared_cm=str(c.overlap.length) if c.overlap else "none",
                own_start=int(c.own_start))


def available(panel, decisions, root, person):
    reached = list(routes(panel, decisions, person=person, root=root))
    done = resolved(panel, decisions)
    return reached, opportunities(panel, done, reached), done


def select(panel, pending, decisions, root, person, limit, *,
           whole_pairs=False, peer_threshold=DEFAULT_PEER_THRESHOLD):
    reached, candidates, done = available(panel, decisions, root, person)
    onward = next_targets(panel, done, reached)
    batch = schedule(candidates, reached, pending, limit, person is not None, onward,
                     whole_pairs=whole_pairs, peer_threshold=peer_threshold)
    return reached, candidates, onward, batch


def issue(panel, journal, pending, person, onward, batch, *, preview=False, protocol=PROTOCOL):
    queue = []
    for c in batch:
        key = c.proposal.request
        status = "pending" if key in pending else ("preview" if preview else "issued")
        row = task(panel, c, person, status, protocol=protocol)
        row["onward"] = len(onward[c.proposal.target])
        if status == "issued":
            journal.issue(key, row)
            pending.append(key)
        queue.append(row)
    return queue


def tables(panel, pending, decisions, root, person, reached, candidates, queue, *, protocol=PROTOCOL):
    history = []
    for key, d in decisions.items():
        p = panel.candidates[key]
        history.append(dict(request=key, origin=p.origin, target=p.target, status=d.result,
                            supported_segments=len(d.links), source=d.evidence["source"],
                            source_sha256=d.evidence["source_sha256"]))
    paths = [dict(**basis(r, person), links=len(r.references), references=",".join(r.references)
                  or "none", **coords(r.span)) for r in reached]
    summary = dict(panel=panel.name, release=panel.digest,
                   mode="place" if person is not None else "expand", start=person or root or "all",
                   origins=sum(not r.references for r in reached),
                   historical_people=len({r.last for r in reached}), routes=len(reached),
                   eligible=len(candidates), batch=len(queue), completed=len(decisions),
                   open_requests=len(pending))
    if protocol != PROTOCOL:
        summary["protocol"] = protocol
        summary["min_tract_cm"] = str(protocol_minimum(protocol))
    return {"summary": ([summary], None), "queue": (queue, TASK), "routes": (paths, PATH),
            "reviews": (history, HISTORY)}


def run(panel, *, root=None, person=None, limit=6, state=None, returns=(), min_tract_cm=None,
        peer_threshold=DEFAULT_PEER_THRESHOLD):
    require(state is not None or not returns, "Supply the register that issued these requests")
    protocol = protocol_for(min_tract_cm)
    with transaction(state, panel, protocol=protocol) as journal:
        for row in returns:
            journal.receive(row)
        pending, decisions = journal.load()
        reached, candidates, onward, batch = select(
            panel, pending, decisions, root, person, limit, peer_threshold=peer_threshold)
        queue = issue(panel, journal, pending, person, onward, batch, preview=state is None, protocol=protocol)
        return tables(panel, pending, decisions, root, person, reached, candidates, queue, protocol=protocol)


def export(tables, folder):
    require(not folder.exists(), f"Choose an unused output directory: {folder}")
    folder.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=folder.parent) as tmp:
        out = Path(tmp)/"run"
        out.mkdir()
        for name, (rows, fields) in tables.items():
            save(out/(name+".tsv"), rows, fields)
        out.rename(folder)

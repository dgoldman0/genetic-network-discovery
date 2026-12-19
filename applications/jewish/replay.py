"""Check live handoff behavior on a deliberately restricted historical example."""
from pathlib import Path
from tempfile import TemporaryDirectory

from genetic_network.workflow import run, save
from genetic_network.model import Panel, decode, require

OUT = Path(__file__).resolve().parent/"outputs"


def held_back():
    # The same two pairs were selected at full depth in the original search.
    # Hide all judgments and other edges. This is an integration test of the
    # register, not an attempt to rediscover or rank the pair independently.
    evidence = [decode(line) for line in (OUT/"replay.jsonl").read_text().splitlines()]
    selected = {r[k] for r in evidence for k in ("origin", "target")}
    records = [decode(line) for line in (OUT/"panel.jsonl").read_text().splitlines()]
    rows = [dict(records[0], name="Withheld historical example")]
    for row in records:
        if row["kind"]=="person" and row["id"] in selected:
            rows.append(dict(row, root=row["id"]=="ROQ4"))
    for r in evidence:
        rows.append(dict(kind="proposal", source="06_replay", origin=r["origin"], target=r["target"],
                         span=r.pop("nominated"), seeds=[], peers=None))
    return Panel(rows), evidence


def replay():
    panel, observations = held_back()
    stages = []
    with TemporaryDirectory() as tmp:
        db = Path(tmp)/"review.sqlite"
        for step in range(3):
            tables = run(panel, limit=1, state=db, returns=[receipt] if step else [])
            queue, paths = tables["queue"][0], tables["routes"][0]
            repeated = run(panel, limit=1, state=db)
            require(len(paths) == step+1 and len(queue) == (step < 2), "Opening a new origin")
            require([q["request"] for q in queue] == [q["request"] for q in repeated["queue"][0]],
                    "Queue changed without new evidence")
            require(all(q["status"] == "pending" for q in repeated["queue"][0]), "Duplicate issuance")
            stages.append(dict(returns=step, historical_people=len(paths), route=paths[-1]["path"],
                               next_origin=queue[0]["origin"] if queue else "none",
                               next_target=queue[0]["target"] if queue else "none"))
            if step < 2:
                require(queue[0]["origin"] == observations[step]["origin"], "Order of selection")
                receipt = dict(observations[step], request=queue[0]["request"])
        require(stages[-1]["route"] == "ROQ4>I13862.AG>I14738.SG", "Historical path")
    return stages


def report(folder):
    folder.mkdir(parents=True, exist_ok=True)
    panel = Panel.read(OUT/"panel.jsonl")
    save(folder/"handoff.tsv", replay())
    with TemporaryDirectory() as tmp:
        first = run(panel, state=Path(tmp)/"batch.sqlite")
    save(folder/"batch.tsv", *first["queue"])
    save(folder/"summary.tsv", *first["summary"])
    targets = {r["target"] for r in first["queue"][0]}
    followups = [p for p in panel.candidates.values()
                 if p.origin in targets and p.target not in panel.reserved]
    save(folder/"opportunities.tsv", [dict(
        if_all_pass=len(targets), windows=len(followups),
        pairs=len({(p.origin, p.target) for p in followups}),
        destinations=len({p.target for p in followups}))])
    matches = []
    for name in ("B0124", "B0417"):
        rows = run(panel, person=name)["routes"][0]
        link, = [r for r in rows if r["seed"] == "S01068" and r["links"]]
        require((link["path"], link["chrom"], link["start_cm"], link["end_cm"]) ==
                ("ROQ7>I14852.AG.TW", 1, "90.3504", "99"), "Historical overlap")
        matches.append(link)
    save(folder/"overlap.tsv", matches)
    other = run(panel, person="B0010")
    save(folder/"directed.tsv", *other["queue"])
    require(other["queue"][0][0]["target"]=="I26752.AG", "Known chromosome 1 lead")
    empty = run(panel, person="A0008")
    require(not empty["routes"][0] and not empty["queue"][0], "Known empty start")


if __name__ == "__main__":
    report(OUT)

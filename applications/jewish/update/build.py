"""Build a successor from the frozen application and reviewed public surveys."""
from hashlib import sha256

from genetic_network.model import Panel, Span, decode, encode, require
from genetic_network.review import PROTOCOL
from genetic_network.workflow import coords, save

from .evidence import EVIDENCE, MANIFEST, OLD, ORIGINAL, REV, SHORT, load, pair, review

BATCH = "a22311ec444c1d29cca24285b8a6ee326f748f84eb23f264a196e6b5a1d673e8"
STAGES = ("4b", "4d")


def span(r):
    return Span.parse([int(r[k]) for k in ("chrom","start_bp","end_bp")] +
                      [r["start_cm"], r["end_cm"]])


def original():
    records = [decode(line) for line in (OLD/"panel.jsonl").read_text(encoding="utf8").splitlines()]
    panel = Panel(records)
    require(panel.digest == ORIGINAL and sha256((OLD/"batch.tsv").read_bytes()).hexdigest() == BATCH,
            "Unexpected original panel or outstanding batch")
    return panel, records


def retire(old, surveys, windows):
    rows = []
    for p in old.candidates.values():
        key = pair(p.origin, p.target)
        survey = surveys.get(key)
        if not survey or survey["coverage"] != "1":
            continue
        matching = [r for r in windows if pair(r["a"], r["b"]) == key and
                    r["stage"] == survey["stage"] and
                    span(r).intersect(p.span, old.minimum) is not None]
        require(len(matching) == 1, "Expected one recorded test for each removed nomination")
        r = matching[0]
        measured = span(r)
        require((measured.start_bp, measured.end_bp) == (p.span.start_bp, p.span.end_bp),
                "Unmatched physical window")
        rows.append(dict(previous=p.request, source=p.source, stage=r["stage"],
                         origin=p.origin, target=p.target, **coords(p.span),
                         measured_start_cm=r["start_cm"], measured_end_cm=r["end_cm"],
                         overlap_cm=r["overlap_cm"], window_result=r["source_verdict"],
                         genome_main=survey["main"], genome_with_short=survey["with_short"],
                         previously_reserved=int(bool(set(key) & old.reserved))))
    return rows


def assemble(old, records, people, retired, candidates, level, stages=STAGES):
    require(level in ("main","exploratory","ceiling") and stages in (STAGES, ("4b",)), "Study arm")
    removed = {x["previous"] for x in retired if x["stage"] in stages}
    profiles = {}
    for x in people.values():
        i = x["direct"]
        attrs = dict(site=x["site"], mean_ce=x["mean_ce"], date=x["full_date"],
                     assay=x["assay"], review=x["review"])
        if i in old.people:
            require(all(old.people[i][k] == v for k,v in attrs.items()), "Profile conflict " + i)
        if x["group"] in stages and x["eligible"] == "1":
            profiles[i] = dict(kind="person", id=i, root=False, reserved=False, **attrs)
    require(old.reserved <= profiles.keys(), "Unresolved reserve")
    title = f"{old.name} / {'+'.join(stages)} / {level}"
    result = [dict(records[0], name=title, previous=old.digest, evidence=MANIFEST, revision=REV,
                   protocol={"main":PROTOCOL, "exploratory":PROTOCOL+"+"+SHORT,
                             "ceiling":"diagnostic-only"}[level])]
    for r in records[1:]:
        if r["kind"] == "person" and r["id"] in old.reserved:
            r = dict(r, reserved=False)
        if r["kind"] == "proposal" and sha256((old.digest + encode(r)).encode()).hexdigest() in removed:
            continue
        result.append(r)
    result.extend(profiles[i] for i in sorted(profiles.keys() - old.people.keys()))
    for x in candidates:
        if x["stage"] not in stages:
            continue
        if level == "ceiling" or x["status"] == "main" or level == x["status"] == "exploratory":
            result.append(dict(kind="link", a=x["a"], b=x["b"], span=span(x).values(), ref="10/"+x["ref"]))
    panel = Panel(result)
    require(not panel.reserved and old.roots == panel.roots and old.modern == panel.modern and
            old.entries == panel.entries and old.links == panel.links[:len(old.links)] and
            len(panel.candidates) == len(old.candidates)-len(removed), "Unexpected application change")
    return panel, result


def build(dest):
    old, records = original()
    data = load(EVIDENCE)
    people, surveys, candidates = review(data)
    retired = retire(old, surveys, data["focal"])
    save(dest/"retired.tsv", retired)
    save(dest/"inputs.tsv", [dict(file="applications/jewish/"+path, sha256=digest) for path,digest in
         (("outputs/panel.jsonl",ORIGINAL), ("outputs/batch.tsv",BATCH),
          ("update/evidence/manifest.tsv",MANIFEST))])
    links = []
    for x in candidates:
        if x["status"] in ("main","exploratory"):
            links.append(dict(ref="10/"+x["ref"], stage=x["stage"], tier=x["status"], kind=x["kind"],
                              a=x["a"], a_role=people[x["left"]]["role"],
                              b=x["b"], b_role=people[x["right"]]["role"],
                              **coords(span(x)), length_cm=x["length_cm"], check=x["check"], audit=x["audit"]))
    save(dest/"admitted.tsv", links)
    panels = {"original":old}
    for stages in (("4b",), STAGES):
        for level in ("main","exploratory","ceiling"):
            if stages != STAGES and level == "ceiling":
                continue
            panel, rows = assemble(old, records, people, retired, candidates, level, stages)
            panels[level + ("_4b" if stages != STAGES else "")] = panel
            if stages == STAGES and level != "ceiling":
                path = dest/("panel.jsonl" if level == "main" else "exploratory.jsonl")
                path.write_text("".join(encode(r)+"\n" for r in rows), encoding="utf8")
                require(Panel.read(path).digest == panel.digest, "Release write")
    return panels

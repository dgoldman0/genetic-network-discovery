"""Audit the two successor panels, the survey handoff and all search results offline."""
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from genetic_network.model import Panel, require

from .evidence import EVIDENCE, OUT, import_study, pair, read
from .replay import report

MAIN = "1d1d1467c24e5b0c23fbb3c11ea58d5002daaccfb5bf2b55ecd263216daf9c5a"
EXPLORATORY = "7008c5f73e510d18d3b136a9e95cf1049d30defce9327dc886de154d3df40607"


def compare(actual, expected):
    require({p.name for p in actual.iterdir()} == {p.name for p in expected.iterdir()}, "File inventory")
    for path in actual.iterdir():
        require(path.read_bytes() == (expected/path.name).read_bytes(), path.name)


def verify(source=None):
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        if source is not None:
            import_study(source, folder/"evidence")
            compare(folder/"evidence", EVIDENCE)
        report(folder/"results")
        compare(folder/"results", OUT)
    main = Panel.read(OUT/"panel.jsonl")
    exploratory = Panel.read(OUT/"exploratory.jsonl")
    require((main.digest,exploratory.digest) == (MAIN,EXPLORATORY), "Release identities")
    require(all(l.span.length >= 12 for l in main.links), "Short segment admitted to main")
    require(Counter(pair(l.a,l.b) for l in main.links[122:]) == {("I33809.TW","I33893.TW"):17},
            "Expected one new long-segment pair")
    require({l.ref for l in exploratory.links if l.span.length < 12} ==
            {"10/4b/225","10/4b/293","10/4b/363","10/4b/470","10/4d/54"}, "Short evidence")
    comparisons = read(OUT/"comparison.tsv")
    fields = ["segments","linked_pairs","reached","eligible","with_extension","modern_pairs","intervals"]
    require({r["scenario"]:tuple(int(r[k]) for k in fields) for r in comparisons} == {
        "original": (122,69,28,296,122,103,110), "main_4b": (139,70,28,296,122,103,110),
        "exploratory_4b": (143,73,31,296,125,105,112), "main": (139,70,28,290,122,103,110),
        "exploratory": (144,74,32,290,125,105,112), "ceiling": (160,83,39,290,125,105,112)},
        "Reach and placement")
    require(all(int(r["registered"]) == 1916 and int(r["with_entry"]) == 619 for r in comparisons),
            "Fixed participant base")
    gains = [x for x in read(OUT/"intervals.tsv") if x["new"]=="1"]
    require(len(gains)==2 and all(x["scenario"]=="exploratory" and x["references"]=="10/4b/225"
                                  and x["destination"]=="R51.SG" for x in gains), "Modern extensions")
    removed = read(OUT/"retired.tsv")
    carried = read(OUT/"handoff.tsv")
    require(len(removed)==9 and sum(int(r["previously_reserved"]) for r in removed)==3
            and all(r["overlap_cm"]=="0" for r in removed), "Removed windows")
    require(len(carried)==6 and not {r["previous"] for r in removed} & {r["previous"] for r in carried}
            and all(r["status"]=="pending" for r in read(OUT/"batch.tsv")), "Unanswered batch")
    require({r["request"] for r in read(OUT/"example.tsv")} <= {r["previous"] for r in removed},
            "Answered directed nominations")
    people = read(OUT/"participants.tsv")
    example, = [r for r in people if r["participant"]=="B0010"]
    require([example[k+"_eligible"] for k in ("original","main","exploratory")]==["2","0","0"],
            "Directed example")
    print("Verified 1,020 pair surveys, both releases, six carried requests and all public searches.")

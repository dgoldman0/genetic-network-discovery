"""Audit the GEEKOM measurements against withheld counts and independently reproduce the searches."""
from collections import Counter
import csv
from hashlib import sha256
from io import StringIO
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from applications.jewish.automation.prepare import OUT as ARCHIVE
from applications.jewish.update.evidence import OUT as UPDATED,read
from genetic_network.continuity import blocks_from, calibrate
from genetic_network.coordinator import coordinate
from genetic_network.model import Panel, decode, require
from genetic_network.observations import evaluate, filename, pair_key
from genetic_network.placement import placements
from .replay import HERE, PANEL, PIN

OUT=HERE/"outputs"
REV="e5fed6ee4a94476fbd28f34a902f11cc58e4ba62"
STUDY="modern_placement/11_calibration/"


def check_inputs(source):
    def take(path):
        return subprocess.check_output(["git","-C",str(source),"show",REV+":"+STUDY+path])
    def rows(path):
        return list(csv.DictReader(StringIO(take(path).decode()),delimiter="\t"))
    manifest={r["file"]:r["sha256"] for r in read(OUT/"inputs.tsv")}
    for k in ("worker.py","inputs.py","counts.py","manifest.tsv"):
        path=k if k!="manifest.tsv" else "outputs/worker_manifest.tsv"
        require(sha256(take(path)).hexdigest()==manifest[k],k)
    require(blocks_from(OUT/"blocks.tsv")==[r["people"].split(",") for r in rows("outputs/blocks.tsv")],
            "Matching blocks")
    for name in ("main","exploratory"):
        require(read(OUT/(name+".tsv"))==[{k:v for k,v in x.items() if k!="scenario"}
                for x in rows("outputs/overlap.tsv") if x["scenario"]==name],"Independent permutation counts")


def evidence(panel, folder):
    truth={}
    for line in (ARCHIVE/"observations.jsonl").read_text().splitlines():
        item=decode(line)
        truth[item["a"],item["b"]]=item
    lookup={pair_key(p):p for p in panel.candidates.values()}
    require(len(lookup)==len(truth)==325,"Whole-pair inventory")
    verdicts=Counter()
    manifest={r["file"]:r["sha256"] for r in read(OUT/"inputs.tsv")}
    require(manifest["panel.jsonl"]==PIN==panel.digest,"Replay panel")
    for payload in (OUT/"measured.jsonl").read_bytes().splitlines(keepends=True):
        text=payload.decode()
        item=decode(text)
        key=item["a"],item["b"]
        p=lookup.pop(key)
        expected=truth[key]
        require(item==dict(expected,source="public_direct_counts/"+manifest["manifest.tsv"]),
                "Direct marker evidence changed")
        verdicts[evaluate(panel,p.request,text).result]+=1
        (folder/filename(panel,p)).write_bytes(payload)
    require(not lookup and verdicts=={"pass":69,"fail":22,"sparse":3,"no_tract":231},"Survey verdicts")


def check_runs(panel, folder):
    sequence=read(OUT/"sequence.tsv")
    batches=read(OUT/"batches.tsv")
    runs=read(OUT/"runs.tsv")
    require([(x["start"],x["resume"],x["limit"],x["pair_budget"]) for x in runs]==
            [("ROQ4","0","6","12"),("ROQ4","1","6","313"),("all","0","16","325")],"Run design")
    timings=read(OUT/"elapsed.tsv")
    require(len(timings)==len(runs) and all(x["start"]==r["start"] and x["resume"]==r["resume"] and
            0<float(x["seconds"])<180 for r,x in zip(runs,timings,strict=True)),"Elapsed times")
    offsets=Counter()
    actual=[]
    for row in runs:
        key=row["start"]
        state=folder/(key+".sqlite")
        report=coordinate(panel,state=state,observations=folder,worker=["never-launch-for-cached-surveys"],
                          rounds=60,seconds=180,limit=int(row["limit"]),max_pairs=int(row["pair_budget"]),
                          root=None if key=="all" else key)
        record=report["summary"][0][0]
        require(record["worker_batches"]==0 and record["cached_pairs"]==int(row["worker_pairs"]) and
                row["cached_pairs"]=="0" and row["worker_batches"]==row["rounds"],"Cache or worker counts")
        for field in ("rounds","selected","returned","historical_people","completed","stop"):
            require(str(record[field])==row[field],"Replay field "+field)
        p=placements(panel,state=state)["summary"][0][0]
        require((int(row["participants"]),int(row["intervals"]))==(p["with_extension"],p["intervals"]),
                "Placement reach")
        for x in report["attempts"][0]:
            actual.append(dict(start=key,round=str(offsets[key]+x["round"]),**{k:str(x[k]) for k in
                            ("request","path","target","chrom","outcome","sha256")}))
        offsets[key]+=record["rounds"]
    require(actual==sequence and len(actual)==467 and len(batches)==sum(offsets.values())==45,"Run order")
    for key in offsets:
        fields=lambda rows:[[v for k,v in r.items() if k!="sha256"] for r in rows if r["start"]==key]
        require(fields(sequence)==fields(read(ARCHIVE/"comparisons.tsv")),"Archived selection order")
    require(len({(b["start"],b["round"]) for b in batches})==45,"Duplicate batch")
    for b in batches:
        group=[panel.candidates[x["request"]] for x in sequence if
               (x["start"],x["round"])==(b["start"],b["round"])]
        require(len(group)==int(b["selected"])==int(b["sent"])==int(b["produced"])>0
                and int(b["cached"])==0 and len({i for p in group for i in pair_key(p)})==int(b["samples"]),
                "Worker batch or sample count")


def verify(source=None):
    if source:
        check_inputs(source)
    panel=Panel.read(PANEL)
    with TemporaryDirectory() as tmp:
        folder=Path(tmp)
        evidence(panel,folder)
        check_runs(panel,folder)
    for name,path in (("main","panel.jsonl"),("exploratory","exploratory.jsonl")):
        tables=calibrate(Panel.read(UPDATED/path),blocks_from(OUT/"blocks.tsv"))
        require(tables["summary"][0][0]["movable_entries"]==1497 and
                [{k:str(v) for k,v in x.items()} for x in tables["sensitivity"][0]]==read(OUT/(name+".tsv")),
                "Matched continuity")
    print("Verified 45 worker batches, 325 distinct direct-call surveys and both matched placement comparisons.")

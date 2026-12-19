"""Read the scored public studies without authorizing short segments as journal returns."""
from collections import Counter
import csv
from hashlib import sha256
from pathlib import Path
import subprocess

from genetic_network.model import Span, label, number, require
from genetic_network.review import FIELDS, decide, tract
from genetic_network.workflow import save

HERE = Path(__file__).resolve().parent
OUT = HERE/"outputs"
OLD = HERE.parent/"outputs"
EVIDENCE = HERE/"evidence"
REV = "84b17c9e727cbe067fb5edbe1e38a2ae18d186c8"
STUDY = "modern_placement/10_network_update/outputs"
ORIGINAL = "07b5c6b7c7fc692dc391e138c5a5ef072870a4f172bc8e46b7c2c914e54ff299"
SHORT = "retrospective-stage4-ibd1-6-to-12-v1"
MANIFEST = "2b3d5c065de6bb76c3ba55d325724956047d59fc127344f85712ae03c162cac1"
SOURCES = ("people","counts","tracts","review","segments","focal","control","inputs")


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def import_study(repo, folder):
    folder.mkdir(parents=True, exist_ok=False)
    records = []
    for name in SOURCES:
        path = f"{STUDY}/{name}.tsv"
        data = subprocess.check_output(["git","-C",str(repo),"show",f"{REV}:{path}"])
        (folder/(name+".tsv")).write_bytes(data)
        records.append(dict(repository="jewish-genetics", revision=REV, file=path,
                            size_bytes=len(data), sha256=sha256(data).hexdigest()))
    save(folder/"manifest.tsv",records)


def load(folder):
    manifest = folder/"manifest.tsv"
    require(sha256(manifest.read_bytes()).hexdigest()==MANIFEST,"Unrecognized public update")
    tables = {}
    for name,r in zip(SOURCES,read(manifest),strict=True):
        path = folder/(name+".tsv")
        require((r["revision"],r["file"])==(REV,f"{STUDY}/{path.name}") and
                path.stat().st_size==int(r["size_bytes"]) and
                sha256(path.read_bytes()).hexdigest()==r["sha256"],"Changed evidence: "+name)
        tables[name]=read(path)
    return tables


def short_tract(row, build):
    """A separate, retrospective reader. Never used to accept a live response."""
    require(set(row)=={"segment","span","check","audit"} and build=="GRCh37","Short study schema")
    label(row["segment"])
    s=Span.parse(row["span"])
    require(s.chrom<=22 and 6<=s.length<12,"Outside short study")
    for c,x,y in ((6,25000000,35000000),(8,7000000,13000000)):
        require(s.chrom!=c or s.end_bp<x or s.start_bp>y,"Masked short tract")
    return s,decide(row["check"]),decide(row["audit"])


def pair(a,b):
    return tuple(sorted((a,b)))


def review(data):
    people={x["person"]:x for x in data["people"]}
    require(len(people)==len({r["direct"] for r in people.values()})==55,"Assay identity")
    for r in people.values():
        require(r["build"]=="GRCh37" and r["release"].lower()=="pass" and
                int(r["eligible"])==(number(r["gp99"])>=number(".65")),"Quality")
        for key in ("mean_ce","full_date","assay","source","review"):
            label(r[key])
    surveys={pair(x["a"],x["b"]):x for x in data["review"]}
    require(len(surveys)==len(data["review"])==1020,"Duplicate survey")
    for p,r in surveys.items():
        require(p==pair(people[r["left"]]["direct"],people[r["right"]]["direct"])
                and int(r["coverage"])==all(people[r[k]]["eligible"]=="1" for k in ("left","right")),
                "Survey identity or eligibility")
    reports={x["ref"]:x for x in data["segments"]}
    counts={(x["ref"],x["partition"]):x for x in data["counts"]}
    require(len(counts)==len(data["counts"]) and len(reports)==len(data["segments"]),"Repeated vote")
    seen=set()
    total,passing,long=Counter(),Counter(),Counter()
    candidates=[]
    for x in data["tracts"]:
        ref=x["ref"]
        expected=reports.pop(ref)
        p=pair(x["a"],x["b"])
        require(all(x[k]==surveys[p][k] for k in ("stage","coverage","left","right","a","b")),ref)
        total[p]+=1
        s=Span.parse([int(x["chrom"]),int(x["start_bp"]),int(x["end_bp"]),x["start_cm"],x["end_cm"]])
        require((p,s) not in seen and s.length>=6 and abs(s.length-number(x["length_cm"]))<number(".00051"),
                "Invalid or duplicate segment")
        seen.add((p,s))
        long[p]+=s.length>=12
        require(int(x["clean"])==(x["masked"]=="0" and int(x["markers"])>=220*s.length),"Density")
        if expected["check"]=="excluded":
            require(expected["audit"]=="excluded" and x["clean"]=="0","Exclusion")
            continue
        raw=dict(segment=ref,span=s.values())
        for name in ("check","audit"):
            r=counts.pop((ref,name))
            require(int(r["minimum"])==(12 if s.length>=12 else 6) and
                    r["result"]==expected[name],"Length regime")
            raw[name]={k:r[k] for k in FIELDS}
        reader=tract if s.length>=12 else short_tract
        span,first,second=reader(raw,"GRCh37")
        require((span,first,second)==(s,expected["check"],expected["audit"]),"Disagreement: "+ref)
        if x["raw"]!="1" or x["clean"]!="1" or x["coverage"]!="1":
            require(expected["status"] not in ("main","exploratory"),"Ineligible source")
            continue
        accepted=first==second=="pass"
        level="main" if s.length>=12 else "exploratory"
        require(accepted==(expected["status"]==level),ref)
        if accepted:
            passing[p,level]+=1
        candidates.append(dict(**x,check=first,audit=second,status=expected["status"]))
    require(not counts and not reports,"Unused partition data")
    for p,r in surveys.items():
        require((total[p],long[p],passing[p,"main"],passing[p,"exploratory"])==
                tuple(int(r[k]) for k in ("single","long_n","primary","short")),p)
    return people, surveys, candidates

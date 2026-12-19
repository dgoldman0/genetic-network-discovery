"""A live measurement replay with isolated registers. No recorded votes are read here."""
import argparse
from hashlib import sha256
from pathlib import Path
import sys
import time

from genetic_network.coordinator import coordinate
from genetic_network.journal import snapshot
from genetic_network.model import Panel, require
from genetic_network.placement import placements
from genetic_network.workflow import save

HERE=Path(__file__).resolve().parent
PANEL=HERE.parent/"automation"/"outputs"/"panel.jsonl"
PIN="09aa7b6400f4d38831ed2c9b681bfe64b7683706b6f0f4d744b67ee632ad187d"


def replay(provider, cache, scratch, out):
    panel=Panel.read(PANEL)
    require(panel.digest==PIN,"Frozen public replay")
    scratch.mkdir(parents=True,exist_ok=False)
    out.mkdir(parents=True,exist_ok=False)
    worker=[sys.executable,"-B",str(provider),str(cache)]
    attempts,batches,runs,elapsed=[],[],[],[]
    records={}
    inputs=[]
    for path in (PANEL,provider,provider.parent/"counts.py",provider.parent/"inputs.py",cache/"manifest.tsv"):
        inputs.append(dict(file=path.name,sha256=sha256(path.read_bytes()).hexdigest()))
    for root,limit,budgets in (("ROQ4",6,[12,313]),("all",16,[325])):
        folder=scratch/root
        folder.mkdir()
        db=scratch/(root+".sqlite")
        offset=0
        for restart,budget in enumerate(budgets):
            start=time.monotonic()
            result=coordinate(panel,state=db,observations=folder,worker=worker,rounds=60,seconds=180,
                              max_pairs=budget,root=root if root!="all" else None,limit=limit)
            elapsed.append(dict(start=root,resume=restart,seconds=f"{time.monotonic()-start:.3f}"))
            summary=result["summary"][0][0]
            require(summary["stop"]==("pair_budget" if budget==12 else "exhausted"),"Premature stop")
            pending,decisions=snapshot(db,panel)
            require(not pending and len(decisions)==summary["completed"],"Unfinished register")
            placement=placements(panel,state=db)["summary"][0][0]
            runs.append(dict(start=root,resume=restart,limit=limit,pair_budget=budget,
                             **{k:summary[k] for k in ("stop","rounds","selected","returned","cached_pairs",
                                                      "worker_batches","worker_pairs","historical_people","completed")},
                             participants=placement["with_extension"],intervals=placement["intervals"]))
            for r in result["attempts"][0]:
                data=(folder/r["file"]).read_bytes()
                require(sha256(data).hexdigest()==r["sha256"],"Saved response")
                require(records.setdefault(r["file"],data)==data,"Worker reproducibility")
                attempts.append(dict(start=root,round=r["round"]+offset,
                                     **{k:r[k] for k in ("request","path","target","chrom","outcome","sha256")}))
            for r in result["dispatch"][0]:
                batches.append(dict(start=root,round=r["round"]+offset,
                               **{k:r[k] for k in ("selected","cached","sent","samples","produced")}))
            offset+=summary["rounds"]
    save(out/"inputs.tsv",inputs)
    save(out/"batches.tsv",batches)
    save(out/"runs.tsv",runs)
    save(out/"sequence.tsv",attempts)
    save(out/"elapsed.tsv",elapsed)
    (out/"measured.jsonl").write_bytes(b"".join(records[k] for k in sorted(records)))
    print(len(records),"distinct measurements",len(batches),"batches",elapsed)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for opt in ("provider","cache","scratch","out"):
        p.add_argument("--"+opt,type=Path,required=True)
    replay(**vars(p.parse_args()))

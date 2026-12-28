"""Optional bounded measurement between selection and the ordinary whole-pair review."""
from contextlib import contextmanager, ExitStack
import math
import os
from pathlib import Path
import signal
import subprocess
from tempfile import mkdtemp
import time

from .automation import advance, pending_work
from .engine import DEFAULT_PEER_THRESHOLD
from .journal import transaction
from .model import require
from .observations import check_previous, evaluate, filename, pair_key
from .review import PROTOCOL, protocol_for
from .workflow import issue, save, select

DISPATCH = "round selected cached sent samples produced job".split()


@contextmanager
def exclusive(path):
    """Crash-safe advisory leases for a local POSIX worker, independent of SQLite writes."""
    import fcntl
    with path.open("a") as lease:
        try:
            fcntl.flock(lease, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as e:
            raise ValueError("Measurement coordinator already running") from e
        yield


def reserve(panel, state, root, person, limit, *, protocol=PROTOCOL,
            peer_threshold=DEFAULT_PEER_THRESHOLD):
    with transaction(state, panel, protocol=protocol) as journal:
        pending, decisions = journal.load()
        _, _, onward, batch = select(panel, pending, decisions, root, person, limit,
                                     whole_pairs=True, peer_threshold=peer_threshold)
        queue = issue(panel, journal, pending, person, onward, batch, protocol=protocol)
        previous = {}
        for k,d in decisions.items():
            if not d.whole_pair:
                previous.setdefault(pair_key(panel.candidates[k]),[]).append(d)
        return [r["request"] for r in queue], (tuple(pending),tuple(sorted(decisions))), previous


def invoke(worker, job, deadline):
    """Batch inputs are files, never shell commands. Keep diagnostics on failures."""
    require(deadline > time.monotonic(), "Worker time budget exhausted")
    with (job/"stdout.log").open("xb") as out, (job/"stderr.log").open("xb") as err:
        process = subprocess.Popen([*worker,str(job)], start_new_session=True,
                                   stdin=subprocess.DEVNULL,stdout=out,stderr=err)
        try:
            code = process.wait(timeout=max(0,deadline-time.monotonic()))
        except BaseException as e:
            try:
                os.killpg(process.pid,signal.SIGKILL)
            except ProcessLookupError:
                pass
            process.wait()
            if isinstance(e,subprocess.TimeoutExpired):
                raise ValueError(f"Worker deadline expired, retained {job}") from e
            raise
    require(code==0,f"Measurement worker exited {code}, see {job}")


def dispatch(panel, keys, folder, worker, deadline, cycle, previous, *, protocol=PROTOCOL):
    def validate(key, payload):
        decision = evaluate(panel,key,payload.decode("utf8"),protocol=protocol)
        check_previous(previous.get(pair_key(panel.candidates[key]),()),decision)

    missing = {}
    for key in keys:
        name = filename(panel,panel.candidates[key],protocol=protocol)
        path = folder/name
        if path.exists():
            validate(key,path.read_bytes())
        else:
            missing[name] = key
    row = dict(round=cycle,selected=len(keys),cached=len(keys)-len(missing),sent=len(missing),
               samples=0,produced=0,job="none")
    if not missing:
        return row
    job = Path(mkdtemp(prefix="batch-",dir=folder/".jobs"))
    row["job"] = job.name
    work = pending_work(panel,list(missing.values()),protocol=protocol)
    for name,(rows,fields) in work.items():
        save(job/(name+".tsv"),rows,fields)
    row["samples"] = len(work["samples"][0])
    results = job/"results"
    results.mkdir()
    invoke(worker,job,deadline)
    # Prepare the entire response before making any new result visible.
    require(results.is_dir() and not results.is_symlink(), "Worker replaced its results directory")
    validated = []
    for path in sorted(results.iterdir()):
        require(path.name in missing and path.is_file() and not path.is_symlink(),
                f"Unexpected worker output {path}")
        payload = path.read_bytes()
        validate(missing[path.name],payload)
        validated.append((path.name,payload))
    for name,payload in validated:
        # Link a complete private copy without overwriting a concurrent file.
        staged = job/("validated-"+name)
        staged.write_bytes(payload)
        target = folder/name
        try:
            os.link(staged,target)
        except FileExistsError:
            require(target.read_bytes()==payload,"Conflicting result published during measurement")
    row["produced"]=len(validated)
    return row


def coordinate(panel, *, state, observations, worker, rounds, max_pairs, seconds,
               root=None, person=None, limit=6, min_tract_cm=None, peer_threshold=DEFAULT_PEER_THRESHOLD):
    """Select, measure and review until the first limit, missing survey or exhausted search."""
    require(os.name=="posix","Local workers require POSIX process groups and advisory locks")
    require(state is not None and str(state)!=":memory:", "Use a persistent worker register")
    require(isinstance(worker,(list,tuple)) and worker and all(isinstance(x,str) and x for x in worker),
            "Specify an executable and its arguments")
    require(all(type(v) is int and v>0 for v in (limit,max_pairs,rounds)), "Invalid batch or pair limit")
    require(type(seconds) in (float,int) and math.isfinite(seconds) and seconds>0, "Invalid time budget")
    protocol = protocol_for(min_tract_cm)
    clock = time.monotonic
    deadline = clock()+seconds
    folder = Path(observations).resolve()
    require(folder.is_dir(),"Choose an existing observation directory")
    db = Path(state).resolve()
    db.parent.mkdir(parents=True,exist_ok=True)
    jobs = folder/".jobs"
    jobs.mkdir(exist_ok=True)
    progress,attempts,launches = [],[],[]
    used=0
    with ExitStack() as stack:
        for lock in (db.with_name(db.name+".worker.lock"), jobs/"worker.lock"):
            stack.enter_context(exclusive(lock))
        for cycle in range(1,rounds+1):
            if clock()>=deadline:
                require(progress,"Expired before the first batch")
                stop="deadline"
                break
            size=min(limit,max_pairs-used)
            keys, snapshot, previous = reserve(panel, db, root, person, size, protocol=protocol,
                                               peer_threshold=peer_threshold)
            if keys:
                launches.append(dispatch(panel,keys,folder,worker,deadline,cycle,previous,protocol=protocol))
            result=advance(panel,state=db,observations=folder,root=root,person=person,limit=size,
                           reserved=(keys,snapshot),min_tract_cm=min_tract_cm,peer_threshold=peer_threshold)
            used+=len(keys)
            progress.extend(dict(r,round=cycle) for r in result["rounds"][0])
            attempts.extend(dict(r,round=cycle) for r in result["attempts"][0])
            stop=result["summary"][0][0]["stop"]
            if stop=="exhausted":
                break
            if progress[-1]["missing"]:
                stop="waiting"
                break
            if used==max_pairs:
                stop="pair_budget"
                break
            if cycle==rounds:
                stop="round_budget"
    for name,rows in (("rounds",progress),("attempts",attempts)):
        result[name]=(rows,result[name][1])
    result["dispatch"]=(launches,DISPATCH)
    result["summary"][0][0].update(stop=stop,rounds=len(progress),selected=used,
        returned=sum(r["returned"] for r in progress),worker_batches=sum(r["sent"]>0 for r in launches),
        worker_pairs=sum(r["sent"] for r in launches),cached_pairs=sum(r["cached"] for r in launches))
    return result

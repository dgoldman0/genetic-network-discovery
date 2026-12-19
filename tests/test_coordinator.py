"""Exercise the public worker protocol with a small external process."""
import csv
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from genetic_network.coordinator import coordinate, exclusive
from genetic_network.journal import snapshot
from genetic_network.model import Panel, encode
from genetic_network.workflow import run
from tests.test_engine import example, obs, person, proposal, response

SCRIPT = '''import csv, json, pathlib, sys, time
job=pathlib.Path(sys.argv[-1])
mode=sys.argv[1]
with (job/"pairs.tsv").open() as f:
    batch=list(csv.DictReader(f, delimiter="\\t"))
with (job/"samples.tsv").open() as f:
    samples=list(csv.DictReader(f, delimiter="\\t"))
assert len(samples)==len({p[k] for p in batch for k in ("a","b")})
if mode=="wait": time.sleep(5)
for i,item in enumerate(batch):
    if mode=="partial" and i: break
    if mode=="missing": break
    path=job/"results"/item.pop("file")
    item.pop("requests")
    counts=COUNTS
    item.update(complete=True,source="synthetic",tracts=[dict(segment="1",span=[1,150,270,15,27],
                                                            check=counts,audit=counts)])
    if mode=="other" and i: item.update(release="different")
    if mode=="invalid": item.update(complete=False)
    if mode=="extra": (job/"results"/"other.json").write_text("{}")
    path.write_text(json.dumps(item))
    if mode=="crash": sys.exit(21)
'''.replace("COUNTS",repr(obs()))


@unittest.skipUnless(os.name=="posix","Local workers require POSIX process groups")
class CoordinatorTest(unittest.TestCase):
    def setUp(self):
        tmp=TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work=Path(tmp.name)
        self.state=self.work/"state.sqlite"
        self.folder=self.work/"observations"
        self.folder.mkdir()
        self.script=self.work/"worker with spaces.py"
        self.script.write_text(SCRIPT)
        self.panel=Panel(example())

    def go(self,mode="ok",**options):
        args=dict(observations=self.folder,state=self.state,limit=6,rounds=5,max_pairs=8,
                  seconds=5,worker=[sys.executable,"-B",str(self.script),mode])
        return coordinate(self.panel,**dict(args,**options))

    def two(self):
        self.panel=Panel(example()+[person("W",700),proposal("X","W",[1,100,220,10,22])])

    def test_pair_budget_resume_and_cached_placement(self):
        result=self.go(max_pairs=1)
        self.assertEqual(result["summary"][0][0]["stop"],"pair_budget")
        self.assertEqual(result["dispatch"][0][0]["samples"],2)
        self.assertEqual(len(snapshot(self.state,self.panel)[1]),1)
        again=self.go()
        self.assertEqual([r["target"] for r in again["attempts"][0]],["Z"])
        self.assertEqual(again["summary"][0][0]["stop"],"exhausted")
        other=self.work/"other.sqlite"
        cached=self.go(mode="crash",person="P",state=other)
        self.assertEqual([a["outcome"] for a in cached["attempts"][0]],["pass","pass"])
        self.assertEqual(cached["summary"][0][0]["cached_pairs"],2)
        self.assertEqual(cached["summary"][0][0]["worker_batches"],0)
        self.assertEqual(self.go()["dispatch"][0],[])

    def test_multiple_windows_one_measurement(self):
        self.panel=Panel(example()+[proposal("X","Y",[1,130,240,13,25])])
        run(self.panel,state=self.state,limit=2)
        result=self.go(rounds=1)
        self.assertEqual(result["summary"][0][0]["stop"],"round_budget")
        self.assertEqual(result["summary"][0][0]["worker_pairs"],1)
        self.assertEqual(len(snapshot(self.state,self.panel)[1]),2)

    def test_worker_failure_preserves_requests(self):
        for mode in ("crash","invalid","extra","wait"):
            with self.assertRaises(ValueError):
                self.go(mode=mode,seconds=0.12 if mode=="wait" else 5)
            self.assertEqual(len(snapshot(self.state,self.panel)[0]),1)
            self.assertEqual(list(self.folder.glob("*.json")),[])
        self.assertEqual(len(list((self.folder/".jobs").glob("batch-*"))),4)
        self.assertEqual(self.go()["summary"][0][0]["completed"],2)

    def test_empty_or_partial_batch(self):
        self.two()
        self.assertEqual(self.go("missing")["summary"][0][0]["stop"],"waiting")
        result=self.go("partial")
        self.assertEqual(result["summary"][0][0]["stop"],"waiting")
        self.assertEqual(result["summary"][0][0]["returned"],1)
        self.assertEqual(result["dispatch"][0][0]["samples"],3)
        self.assertEqual(result["summary"][0][0]["open_requests"],1)
        self.assertEqual(self.go()["summary"][0][0]["completed"],3)

    def test_bad_second_record_releases_neither(self):
        self.two()
        with self.assertRaisesRegex(ValueError,"Wrong release"):
            self.go("other")
        self.assertEqual(list(self.folder.glob("*.json")),[])
        self.assertEqual(len(snapshot(self.state,self.panel)[0]),2)
        self.assertEqual(self.go()["summary"][0][0]["completed"],3)

    def test_conflicting_window_stays_out_of_cache(self):
        self.panel=Panel(example()+[proposal("X","Y",[1,130,240,13,25])])
        first,=run(self.panel,state=self.state,limit=1)["queue"][0]
        run(self.panel,state=self.state,returns=[response(first,span=[1,170,310,17,31])],limit=1)
        with self.assertRaisesRegex(ValueError,"conflicts with an earlier window"):
            self.go()
        self.assertEqual(list(self.folder.glob("*.json")),[])
        self.assertEqual(len(snapshot(self.state,self.panel)[1]),1)

    def test_worker_leases(self):
        with exclusive(self.work/"state.sqlite.worker.lock"):
            with self.assertRaisesRegex(ValueError,"already running"):
                self.go()
        with exclusive(self.folder/".jobs"/"worker.lock"):
            with self.assertRaisesRegex(ValueError,"already running"):
                self.go(state=self.work/"elsewhere.sqlite")
        self.assertFalse(self.state.exists())

    def test_changed_register(self):
        self.two()
        def interrupt(*args):
            run(self.panel,state=self.state,limit=2)
        with patch("genetic_network.coordinator.invoke",side_effect=interrupt):
            with self.assertRaisesRegex(ValueError,"Register changed"):
                self.go(limit=1)
        self.assertEqual(len(snapshot(self.state,self.panel)[0]),2)

    def test_no_work_without_valid_budget(self):
        for changes in (dict(seconds=0), dict(max_pairs=-1), dict(rounds=None), dict(worker=[]),
                        dict(state=None),dict(limit=False),dict(seconds=float("inf"))):
            with self.assertRaises(ValueError):
                self.go(**changes)
        self.assertFalse(self.state.exists())

    def test_cli(self):
        path=self.work/"panel.jsonl"
        path.write_text("".join(encode(r)+"\n" for r in example()))
        out=self.work/"result"
        cmd=[sys.executable,"-B","-m","genetic_network","expand",str(path),"--state",str(self.state),
             "--observations",str(self.folder),"--out",str(out),"--rounds","5","--seconds","5",
             "--max-pairs","2","--worker",sys.executable,"-B",str(self.script),"ok"]
        subprocess.run(cmd,check=True,capture_output=True)
        with (out/"dispatch.tsv").open() as f:
            rows=list(csv.DictReader(f,delimiter="\t"))
        self.assertEqual([r["produced"] for r in rows],["1","1"])

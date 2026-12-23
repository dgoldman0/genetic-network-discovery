"""Tests for opt-in configurable minimum autosomal tract length in genetic_network."""
from contextlib import closing
import csv
from decimal import Decimal
from pathlib import Path
import sqlite3
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from genetic_network.automation import advance
from genetic_network.continuity import calibrate
from genetic_network.coordinator import coordinate
from genetic_network.journal import snapshot
from genetic_network.model import Panel, encode
from genetic_network.observations import filename, identity
from genetic_network.placement import placements
from genetic_network.reconsider import review as reconsider_review
from genetic_network.review import (
    DEFAULT_MIN_CM,
    PROTOCOL,
    protocol_for,
    protocol_minimum,
    tract,
)
from genetic_network.workflow import run
from tests.test_engine import example, obs, person, proposal, response


WORKER_8CM = '''import csv, json, pathlib, sys
job = pathlib.Path(sys.argv[-1])
with (job / "pairs.tsv").open() as f:
    batch = list(csv.DictReader(f, delimiter="\\t"))
for item in batch:
    assert item["protocol"] == "reserved-autosomal-ibd1-min8cm-v1", item["protocol"]
    path = job / "results" / item.pop("file")
    item.pop("requests")
    counts = COUNTS
    item.update(
        complete=True,
        source="synthetic-8cm",
        tracts=[dict(segment="seg8", span=[1, 150, 235, 15, "23.5"], check=counts, audit=counts)],
    )
    path.write_text(json.dumps(item))
'''.replace("COUNTS", repr(obs()))


class MinTractCmTest(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.work = Path(self.tmp.name)
        self.panel = Panel(example())

    def test_protocol_canonicalization_and_parsing(self):
        for raw in (None, 12, "12", "12.0", "12.00", Decimal("12.0")):
            self.assertEqual(protocol_for(raw), PROTOCOL)
        self.assertEqual(protocol_minimum(PROTOCOL), DEFAULT_MIN_CM)

        cases = [
            (8, "reserved-autosomal-ibd1-min8cm-v1", Decimal("8")),
            ("8.0", "reserved-autosomal-ibd1-min8cm-v1", Decimal("8")),
            ("8.50", "reserved-autosomal-ibd1-min8.5cm-v1", Decimal("8.5")),
            (100, "reserved-autosomal-ibd1-min100cm-v1", Decimal("100")),
            ("0.250", "reserved-autosomal-ibd1-min0.25cm-v1", Decimal("0.25")),
            (15, "reserved-autosomal-ibd1-min15cm-v1", Decimal("15")),
        ]
        for raw, expected_proto, expected_min in cases:
            proto = protocol_for(raw)
            self.assertEqual(proto, expected_proto)
            self.assertEqual(protocol_minimum(proto), expected_min)

        for bad in (0, -1, "0", "-8", "NaN", "inf", True, False, "bad"):
            with self.assertRaises(ValueError):
                protocol_for(bad)

        for bad_proto in (
            "",
            "unregistered",
            "reserved-autosomal-ibd1-min12cm-v1",
            "reserved-autosomal-ibd1-min08cm-v1",
            "reserved-autosomal-ibd1-min8.0cm-v1",
            "reserved-autosomal-ibd1-min0cm-v1",
            "reserved-autosomal-ibd1-min-8cm-v1",
            None,
        ):
            with self.assertRaises(ValueError):
                protocol_minimum(bad_proto)

    def test_tract_thresholds_and_masks(self):
        row_8 = dict(segment="s8", span=[1, 100, 180, "10", "18"], check=obs(), audit=obs())
        row_799 = dict(segment="s799", span=[1, 100, 180, "10", "17.99"], check=obs(), audit=obs())
        masked_8 = dict(segment="m8", span=[6, 26000000, 29000000, "10", "18"], check=obs(), audit=obs())

        with self.assertRaises(ValueError):
            tract(row_8, "GRCh37")
        self.assertEqual(tract(row_8, "GRCh37", min_cm=8)[1:], ("pass", "pass"))
        with self.assertRaises(ValueError):
            tract(row_799, "GRCh37", min_cm=8)
        with self.assertRaises(ValueError):
            tract(masked_8, "GRCh37", min_cm=8)
        with self.assertRaises(ValueError):
            tract(row_8, "GRCh37", min_cm=True)

    def test_manual_returns_register_binding_and_readonly_readers(self):
        state_v1 = self.work / "v1.sqlite"
        state_8 = self.work / "min8.sqlite"

        # Default 12 cM keeps exact legacy summary keys and schema (no protocol table).
        preview_v1 = run(self.panel, state=state_v1)
        self.assertNotIn("protocol", preview_v1["summary"][0][0])
        self.assertNotIn("min_tract_cm", preview_v1["summary"][0][0])
        with closing(sqlite3.connect(state_v1)) as db:
            tables = {r[0] for r in db.execute("SELECT name FROM sqlite_master WHERE type='table'")}
            self.assertEqual(tables, {"release", "tasks"})
        with self.assertRaisesRegex(ValueError, "Different measurement protocol"):
            run(self.panel, state=state_v1, min_tract_cm=8)

        # Preview and stateful run with 8 cM bind the canonical protocol.
        proto8 = protocol_for(8)
        preview_8 = run(self.panel, min_tract_cm=8)
        self.assertEqual(preview_8["queue"][0][0]["protocol"], proto8)
        self.assertEqual(preview_8["summary"][0][0]["protocol"], proto8)
        self.assertEqual(preview_8["summary"][0][0]["min_tract_cm"], "8")

        task1, = run(self.panel, person="P", state=state_8, min_tract_cm=8)["queue"][0]
        self.assertEqual(task1["protocol"], proto8)

        # Returning default v1 protocol or a <8 cM tract fails and rolls back.
        with self.assertRaisesRegex(ValueError, "protocol"):
            run(self.panel, state=state_8, min_tract_cm=8, returns=[response(task1, [1, 150, 235, 15, "23.5"])])
        short_ret = dict(response(task1, [1, 150, 225, 15, "22.5"]), protocol=proto8)
        with self.assertRaisesRegex(ValueError, "Ineligible autosomal tract"):
            run(self.panel, state=state_8, min_tract_cm=8, returns=[short_ret])

        # Valid 8.5 cM return is accepted and opens Y -> Z.
        good_ret = dict(response(task1, [1, 150, 235, 15, "23.5"]), protocol=proto8)
        nxt = run(self.panel, person="P", state=state_8, min_tract_cm=8, returns=[good_ret])
        self.assertEqual(nxt["queue"][0][0]["origin"], "Y")
        self.assertEqual(nxt["queue"][0][0]["protocol"], proto8)

        # Reopening the 8 cM register under default 12 cM or 10 cM fails.
        for wrong in (None, 12, 10):
            with self.assertRaisesRegex(ValueError, "Different measurement protocol"):
                run(self.panel, state=state_8, min_tract_cm=wrong)

        # Read-only commands read the 8 cM register automatically without mutating it.
        before = state_8.read_bytes()
        pending, decisions = snapshot(state_8, self.panel)
        self.assertEqual((len(pending), len(decisions)), (1, 1))
        placed = placements(self.panel, state=state_8)
        self.assertEqual(placed["summary"][0][0]["with_extension"], 2)
        cal = calibrate(self.panel, [["X"]], state=state_8, draws=5, seed=1)
        self.assertEqual(cal["summary"][0][0]["completed"], 1)
        rec = reconsider_review(
            self.panel,
            methods={"m": {"version": "1", "modes": ["all"]}},
            state=state_8,
        )
        self.assertEqual(rec["summary"][0][0]["pending_surveys"], 1)
        self.assertEqual(state_8.read_bytes(), before)

        # Deleting the protocol table cannot silently downgrade an 8 cM register to v1.
        with closing(sqlite3.connect(state_8)) as db, db:
            db.execute("DROP TABLE protocol")
        with self.assertRaisesRegex(ValueError, "protocol"):
            snapshot(state_8, self.panel)

    def test_observations_coexist_by_protocol_and_advance(self):
        folder = self.work / "obs"
        folder.mkdir()
        state_8 = self.work / "auto8.sqlite"
        state_12 = self.work / "auto12.sqlite"
        proto8 = protocol_for(8)
        p_y = next(p for p in self.panel.candidates.values() if p.target == "Y")
        p_z = next(p for p in self.panel.candidates.values() if p.target == "Z")

        file12 = filename(self.panel, p_y)
        file8 = filename(self.panel, p_y, protocol=proto8)
        self.assertNotEqual(file12, file8)

        # Write a 12 cM file with no tracts AND an 8 cM file with an 8.5 cM tract in the same directory.
        (folder / file12).write_text(
            encode(dict(**identity(self.panel, p_y), source="s12", complete=True, tracts=[]))
        )
        (folder / file8).write_text(
            encode(
                dict(
                    **identity(self.panel, p_y, protocol=proto8),
                    source="s8",
                    complete=True,
                    tracts=[dict(segment="seg8", span=[1, 150, 235, 15, "23.5"], check=obs(), audit=obs())],
                )
            )
        )
        (folder / filename(self.panel, p_z, protocol=proto8)).write_text(
            encode(
                dict(
                    **identity(self.panel, p_z, protocol=proto8),
                    source="s8z",
                    complete=True,
                    tracts=[dict(segment="seg8z", span=[1, 180, 260, 18, 26], check=obs(), audit=obs())],
                )
            )
        )

        # Default 12 cM run sees only the 12 cM no_tract file.
        res12 = advance(self.panel, state=state_12, observations=folder, rounds=5)
        self.assertEqual(res12["attempts"][0][0]["outcome"], "no_tract")
        self.assertEqual(res12["summary"][0][0]["historical_people"], 1)

        # 8 cM run sees the 8 cM files and completes X -> Y -> Z.
        res8 = advance(self.panel, state=state_8, observations=folder, rounds=5, person="Q", min_tract_cm=8)
        self.assertEqual(res8["summary"][0][0]["stop"], "exhausted")
        self.assertEqual(res8["summary"][0][0]["protocol"], proto8)
        self.assertEqual(res8["summary"][0][0]["min_tract_cm"], "8")
        self.assertEqual(res8["routes"][0][-1]["path"], "X>Y>Z")
        self.assertEqual((res8["routes"][0][-1]["start_cm"], res8["routes"][0][-1]["end_cm"]), ("18", "22"))

    def test_coordinator_and_cli_with_min_tract_cm(self):
        folder = self.work / "coord_obs"
        folder.mkdir()
        state = self.work / "coord8.sqlite"
        script = self.work / "worker8.py"
        script.write_text(WORKER_8CM)
        panel_path = self.work / "panel.jsonl"
        panel_path.write_text("".join(encode(r) + "\n" for r in example()))

        # Invalid min_tract_cm fails before touching state.
        with self.assertRaises(ValueError):
            coordinate(
                self.panel,
                state=state,
                observations=folder,
                worker=[sys.executable, "-B", str(script)],
                rounds=2,
                max_pairs=2,
                seconds=5,
                min_tract_cm=0,
            )
        self.assertFalse(state.exists())

        out = self.work / "cli_out"
        cmd = [
            sys.executable,
            "-B",
            "-m",
            "genetic_network",
            "expand",
            str(panel_path),
            "--state",
            str(state),
            "--observations",
            str(folder),
            "--min-tract-cm",
            "8",
            "--out",
            str(out),
            "--rounds",
            "5",
            "--seconds",
            "5",
            "--max-pairs",
            "2",
            "--worker",
            sys.executable,
            "-B",
            str(script),
        ]
        subprocess.run(cmd, check=True, capture_output=True)
        with (out / "summary.tsv").open() as f:
            summary = list(csv.DictReader(f, delimiter="\t"))[0]
        self.assertEqual(summary["protocol"], "reserved-autosomal-ibd1-min8cm-v1")
        self.assertEqual(summary["min_tract_cm"], "8")
        self.assertEqual(summary["completed"], "2")

        # CLI read-only placements reads the 8 cM register cleanly.
        placed_out = self.work / "placed_out"
        subprocess.run(
            [
                sys.executable,
                "-B",
                "-m",
                "genetic_network",
                "placements",
                str(panel_path),
                "--state",
                str(state),
                "--out",
                str(placed_out),
            ],
            check=True,
            capture_output=True,
        )
        with (placed_out / "summary.tsv").open() as f:
            psummary = list(csv.DictReader(f, delimiter="\t"))[0]
        self.assertEqual(psummary["completed"], "2")
        self.assertEqual(psummary["with_extension"], "2")

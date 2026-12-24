"""Dual-carrier same-locus concordance enumeration, null calibration, and CLI tests."""
import csv
from decimal import Decimal
import json
from pathlib import Path
from random import Random
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from genetic_network.concordance import calibrate_concordance, concordance
from genetic_network.continuity import blocks_from
from genetic_network.journal import snapshot
from genetic_network.model import Panel
from genetic_network.workflow import export, run
from tests.test_engine import example, person, response


def _rich_panel():
    """Synthetic panel with multi-origin seeds, same/cross-block pairs, and controls."""
    records = [
        dict(kind="panel", schema=1, name="concordance-demo", build="GRCh37", min_cm="4"),
        person("A", 1200, root=True),
        person("B", 1250),  # later mean_ce than A (tests undirected link handling!)
        person("C", 1210),
        person("D", 1220),
        person("E", 1180),
        person("R", 1190, reserved=True),
        dict(kind="participant", id="M1"),
        dict(kind="participant", id="M2"),
        dict(kind="participant", id="M3"),
        dict(kind="participant", id="M4"),
        dict(kind="participant", id="M5"),
        # Seed S1 matches A and B directly on chr1:10-22 cM; A-B share chr1:12-24 cM (10 cM overlap)
        dict(kind="entry", seed="S1", a="M1", b="M2", origin="A", span=[1, 1000, 2200, "10", "22"]),
        dict(kind="entry", seed="S1", a="M1", b="M2", origin="B", span=[1, 1000, 2200, "10", "22"]),
        # Seed S1 also matches reserved R (must be ignored!)
        dict(kind="entry", seed="S1", a="M1", b="M2", origin="R", span=[1, 1000, 2200, "10", "22"]),
        # Seed S2 matches A and C directly on chr2:30-42 cM; A-C linked ONLY on chr3 (any-chrom control hit, NOT same-locus!)
        dict(kind="entry", seed="S2", a="M2", b="M3", origin="A", span=[2, 3000, 4200, "30", "42"]),
        dict(kind="entry", seed="S2", a="M2", b="M3", origin="C", span=[2, 3000, 4200, "30", "42"]),
        # Seed S3 matches D and E on chr4:50-62 cM; D-E share chr4:50-55 cM (5 cM overlap: passes 4 cM, fails 8 cM)
        dict(kind="entry", seed="S3", a="M3", b="M4", origin="D", span=[4, 5000, 6200, "50", "62"]),
        dict(kind="entry", seed="S3", a="M3", b="M4", origin="E", span=[4, 5000, 6200, "50", "62"]),
        # Seed S4 matches only single origin A (single-hop only, must not form dual-carrier trio)
        dict(kind="entry", seed="S4", a="M4", b="M5", origin="A", span=[1, 1000, 2200, "10", "22"]),
        # Historical links
        dict(kind="link", a="A", b="B", span=[1, 1200, 2400, "12", "24"], ref="AB_chr1"),
        dict(kind="link", a="A", b="C", span=[3, 1000, 2000, "10", "20"], ref="AC_chr3"),
        dict(kind="link", a="D", b="E", span=[4, 5000, 5500, "50", "55"], ref="DE_chr4"),
        dict(kind="link", a="A", b="R", span=[1, 1000, 2200, "10", "22"], ref="AR_reserved"),
    ]
    return Panel(records)


def _naive_calibrate_score(panel, sub_blocks, mapping, threshold_cm, require_overlap, movable_only, exclude, bin_cm):
    """Independent unoptimized brute-force scorer for verifying fast precomputed permutations."""
    block_sizes = {p: len(g) for g in sub_blocks for p in g}
    pair_spans = {}
    for lk in panel.links:
        if ({lk.a, lk.b} & panel.reserved) or ({lk.a, lk.b} & exclude):
            continue
        pk = tuple(sorted((lk.a, lk.b)))
        pair_spans.setdefault(pk, []).append(lk.span)
    by_seed = {}
    for e in panel.entries:
        if e.origin in panel.reserved or e.origin in exclude or e.span.length < panel.minimum:
            continue
        if movable_only and block_sizes[e.origin] < 2:
            continue
        by_seed.setdefault(e.seed, {})[e.origin] = e
    trios = 0
    loci = set()
    parts = set()
    for _, by_o in sorted(by_seed.items()):
        olist = [by_o[o] for o in sorted(by_o)]
        for i in range(len(olist)):
            for j in range(i + 1, len(olist)):
                e1, e2 = olist[i], olist[j]
                a1, a2 = mapping[e1.origin], mapping[e2.origin]
                if a1 == a2:
                    continue
                lks = pair_spans.get(tuple(sorted((a1, a2))))
                if not lks:
                    continue
                if not require_overlap:
                    trios += 1
                    loci.add((e1.span.chrom, int(e1.span.start_cm // bin_cm)))
                    parts.update((e1.a, e1.b))
                    continue
                s12 = e1.span.intersect(e2.span, threshold_cm)
                if s12 is None:
                    continue
                best = None
                for lsp in lks:
                    ov = s12.intersect(lsp, threshold_cm)
                    if ov is not None and (best is None or (ov.length, -ov.start_bp) > (best.length, -best.start_bp)):
                        best = ov
                if best is not None:
                    trios += 1
                    loci.add((best.chrom, int(best.start_cm // bin_cm)))
                    parts.update((e1.a, e1.b))
    return trios, len(loci), len(parts)


class ConcordanceTest(unittest.TestCase):
    def test_enumeration_undirected_overlap_and_exclusions(self):
        panel = _rich_panel()
        res4 = concordance(panel)
        s4 = res4["summary"][0][0]
        self.assertEqual(s4["mode"], "concordance")
        self.assertEqual(s4["trios"], 2)
        self.assertEqual(s4["loci"], 2)
        self.assertEqual(s4["participants"], 4)  # M1, M2, M3, M4 (M5 is single-origin only)
        self.assertEqual([r["ref"] for r in res4["trios"][0]], ["AB_chr1", "DE_chr4"])
        self.assertEqual([r["overlap_cm"] for r in res4["trios"][0]], ["10", "5"])
        self.assertEqual([r["locus_bin"] for r in res4["loci"][0]], ["chr1:10", "chr4:50"])

        # Raising minimum to 8 cM drops DE_chr4 (5 cM) and keeps AB_chr1 (10 cM)
        res8 = concordance(panel, minimum="8")
        self.assertEqual(res8["summary"][0][0]["trios"], 1)
        self.assertEqual(res8["trios"][0][0]["ref"], "AB_chr1")

        # Symmetrically excluding A removes AB_chr1, leaving only DE_chr4
        res_ex = concordance(panel, exclude=["A"])
        self.assertEqual(res_ex["summary"][0][0]["trios"], 1)
        self.assertEqual(res_ex["trios"][0][0]["ref"], "DE_chr4")
        self.assertEqual(res_ex["summary"][0][0]["excluded"], "A")

    def test_reads_confirmed_state_links_without_mutating_sqlite(self):
        # Add a second direct entry on Y for the same seed t1 in example(), so confirming X-Y creates a concordant trio!
        recs = example() + [
            dict(kind="entry", seed="t1", a="P", b="Q", origin="Y", span=[1, 100, 220, 10, 22]),
        ]
        panel = Panel(recs)
        self.assertEqual(concordance(panel)["summary"][0][0]["trios"], 0)
        with TemporaryDirectory() as tmp:
            db = Path(tmp) / "state.sqlite"
            first, = run(panel, state=db)["queue"][0]
            run(panel, state=db, returns=[response(first)])
            before = db.read_bytes()

            res = concordance(panel, state=db)
            self.assertEqual(res["summary"][0][0]["trios"], 1)
            self.assertEqual(res["summary"][0][0]["loci"], 1)
            self.assertEqual(res["summary"][0][0]["participants"], 2)
            self.assertEqual(db.read_bytes(), before)

            cal = calibrate_concordance(panel, [["X", "Y"]], state=db, minima=["4", "8"], draws=99, seed=7)
            self.assertEqual(cal["sensitivity"][0][0]["obs_trios"], 1)
            self.assertEqual(cal["sensitivity"][0][1]["obs_trios"], 0)  # returned span is 11..18 (7 cM)
            self.assertEqual(db.read_bytes(), before)
            self.assertEqual(len(snapshot(db, panel)[0]), 1)

    def test_calibration_matches_naive_bruteforce_oracle(self):
        panel = _rich_panel()
        blocks = [["A", "B", "C"], ["D"], ["E"]]
        draws, seed = 250, 4242

        for movable_only, exclude in ((False, ()), (True, ()), (False, ("A",))):
            with self.subTest(movable_only=movable_only, exclude=exclude):
                cal = calibrate_concordance(
                    panel,
                    blocks,
                    minima=["4", "8"],
                    draws=draws,
                    seed=seed,
                    movable_only=movable_only,
                    exclude=exclude,
                    any_chrom_control=True,
                    bin_cm=10,
                )
                ex_set = set(exclude)
                sub_blocks = [sorted(p for p in g if p not in ex_set) for g in blocks]
                sub_blocks = [g for g in sub_blocks if g]
                ident = {p: p for g in sub_blocks for p in g}

                rng = Random(seed)
                specs = [("any_chrom", Decimal("4"), False), ("4", Decimal("4"), True), ("8", Decimal("8"), True)]
                nulls = {lbl: ([], [], []) for lbl, _, _ in specs}
                for _ in range(draws):
                    mapping = {}
                    for g in sub_blocks:
                        sh = list(g)
                        rng.shuffle(sh)
                        for o, a in zip(g, sh):
                            mapping[o] = a
                    for lbl, thresh, req_ov in specs:
                        t, l, p = _naive_calibrate_score(
                            panel, sub_blocks, mapping, thresh, req_ov, movable_only, ex_set, Decimal("10")
                        )
                        nulls[lbl][0].append(t)
                        nulls[lbl][1].append(l)
                        nulls[lbl][2].append(p)

                for row, (lbl, thresh, req_ov) in zip(cal["sensitivity"][0], specs, strict=True):
                    ot, ol, op = _naive_calibrate_score(
                        panel, sub_blocks, ident, thresh, req_ov, movable_only, ex_set, Decimal("10")
                    )
                    self.assertEqual(row["minimum_cm"], lbl)
                    self.assertEqual((row["obs_trios"], row["obs_loci"], row["obs_participants"]), (ot, ol, op))
                    nt, nl, np_ = nulls[lbl]
                    self.assertEqual(row["null_trios_mean"], f"{sum(nt)/draws:.4f}")
                    self.assertEqual(row["null_loci_mean"], f"{sum(nl)/draws:.4f}")
                    self.assertEqual(row["null_participants_mean"], f"{sum(np_)/draws:.4f}")
                    self.assertEqual(row["trios_ge"], sum(x >= ot for x in nt))
                    self.assertEqual(row["loci_ge"], sum(x >= ol for x in nl))
                    self.assertEqual(row["participants_ge"], sum(x >= op for x in np_))

    def test_empty_entries_and_multiple_links_per_pair(self):
        # Panel with zero modern participants and zero entries works cleanly.
        empty_panel = Panel([
            dict(kind="panel", schema=1, name="ancient-only", build="GRCh37", min_cm="4"),
            person("A", 1200, root=True),
            person("B", 1200),
            dict(kind="link", a="A", b="B", span=[1, 100, 200, "10", "22"], ref="AB"),
        ])
        res = concordance(empty_panel)
        self.assertEqual(res["summary"][0][0]["trios"], 0)
        self.assertEqual(res["trios"][0], [])
        self.assertEqual(res["loci"][0], [])
        self.assertEqual(res["participants"][0], [])
        with self.assertRaises(ValueError):
            calibrate_concordance(empty_panel, [["A", "B"]], draws=10)

        # Two separate overlapping links between A and B inside one seed window:
        # both witness rows appear in trios.tsv, while quartet count is 1 (longest overlap wins).
        two_link_panel = Panel([
            dict(kind="panel", schema=1, name="two-links", build="GRCh37", min_cm="4"),
            person("A", 1200, root=True),
            person("B", 1200),
            dict(kind="participant", id="M1"),
            dict(kind="participant", id="M2"),
            dict(kind="entry", seed="S1", a="M1", b="M2", origin="A", span=[1, 1000, 3000, "10", "30"]),
            dict(kind="entry", seed="S1", a="M1", b="M2", origin="B", span=[1, 1000, 3000, "10", "30"]),
            dict(kind="link", a="A", b="B", span=[1, 1000, 1500, "10", "15"], ref="short5"),
            dict(kind="link", a="A", b="B", span=[1, 1800, 2800, "18", "28"], ref="long10"),
        ])
        res2 = concordance(two_link_panel)
        self.assertEqual(len(res2["trios"][0]), 2)
        self.assertEqual(res2["summary"][0][0]["trios"], 1)
        self.assertEqual(res2["summary"][0][0]["loci"], 1)
        self.assertEqual(res2["loci"][0][0]["max_overlap_cm"], "10")

    def test_calibrate_minima_above_panel_minimum_filters_short_entries_consistently(self):
        # Panel has min_cm=4 with one 12 cM seed (S_long) and one 6 cM seed (S_short).
        panel = Panel([
            dict(kind="panel", schema=1, name="short-entry-check", build="GRCh37", min_cm="4"),
            person("A", 1200, root=True),
            person("B", 1200),
            person("C", 1200),
            dict(kind="participant", id="M1"),
            dict(kind="participant", id="M2"),
            dict(kind="participant", id="M3"),
            dict(kind="entry", seed="S_long", a="M1", b="M2", origin="A", span=[1, 1000, 2200, "10", "22"]),
            dict(kind="entry", seed="S_long", a="M1", b="M2", origin="B", span=[1, 1000, 2200, "10", "22"]),
            dict(kind="entry", seed="S_short", a="M2", b="M3", origin="A", span=[2, 1000, 1600, "10", "16"]),
            dict(kind="entry", seed="S_short", a="M2", b="M3", origin="C", span=[2, 1000, 1600, "10", "16"]),
            dict(kind="link", a="A", b="B", span=[1, 1000, 2200, "10", "22"], ref="AB_chr1"),
            dict(kind="link", a="A", b="C", span=[3, 1000, 2200, "10", "22"], ref="AC_chr3"),
        ])
        enum8 = concordance(panel, minimum="8")
        cal8 = calibrate_concordance(
            panel, [["A", "B", "C"]], minima=["8"], draws=99, seed=7, any_chrom_control=True
        )
        # Summary and participant counts must match concordance(minimum="8"), excluding 6 cM S_short.
        self.assertEqual(cal8["summary"][0][0]["active_entries"], enum8["summary"][0][0]["active_entries"])
        self.assertEqual(cal8["summary"][0][0]["active_entries"], 2)
        self.assertEqual(cal8["summary"][0][0]["multi_origin_seeds"], 1)
        self.assertEqual(cal8["participants"][0], enum8["participants"][0])
        # any_chrom_control at minima=["8"] sees only S_long (1 hit), not 6 cM S_short.
        self.assertEqual(cal8["sensitivity"][0][0]["minimum_cm"], "any_chrom")
        self.assertEqual(cal8["sensitivity"][0][0]["obs_trios"], 1)
        self.assertEqual(cal8["sensitivity"][0][1]["minimum_cm"], "8")
        self.assertEqual(cal8["sensitivity"][0][1]["obs_trios"], 1)

    def test_validation_guards_and_cli(self):
        panel = _rich_panel()
        with self.assertRaises(ValueError):
            concordance(panel, minimum="3")
        with self.assertRaises(ValueError):
            concordance(panel, exclude=["UNKNOWN"])
        with self.assertRaises(ValueError):
            concordance(panel, bin_cm="0")
        with self.assertRaises(ValueError):
            calibrate_concordance(panel, [["A", "B"]], draws=10)  # missing C, D, E origins
        with self.assertRaises(ValueError):
            calibrate_concordance(panel, [["A", "B", "C", "D", "E", "R"]], draws=10)  # reserved R

        with TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            p_path = tdir / "panel.jsonl"
            # Serialize panel records to JSONL
            recs = [
                dict(kind="panel", schema=1, name="concordance-demo", build="GRCh37", min_cm="4"),
                person("A", 1200, root=True),
                person("B", 1250),
                person("C", 1210),
                person("D", 1220),
                person("E", 1180),
                person("R", 1190, reserved=True),
                dict(kind="participant", id="M1"),
                dict(kind="participant", id="M2"),
                dict(kind="participant", id="M3"),
                dict(kind="participant", id="M4"),
                dict(kind="entry", seed="S1", a="M1", b="M2", origin="A", span=[1, 1000, 2200, "10", "22"]),
                dict(kind="entry", seed="S1", a="M1", b="M2", origin="B", span=[1, 1000, 2200, "10", "22"]),
                dict(kind="entry", seed="S2", a="M2", b="M3", origin="A", span=[2, 3000, 4200, "30", "42"]),
                dict(kind="entry", seed="S2", a="M2", b="M3", origin="C", span=[2, 3000, 4200, "30", "42"]),
                dict(kind="entry", seed="S3", a="M3", b="M4", origin="D", span=[4, 5000, 6200, "50", "62"]),
                dict(kind="entry", seed="S3", a="M3", b="M4", origin="E", span=[4, 5000, 6200, "50", "62"]),
                dict(kind="link", a="A", b="B", span=[1, 1200, 2400, "12", "24"], ref="AB_chr1"),
                dict(kind="link", a="A", b="C", span=[3, 1000, 2000, "10", "20"], ref="AC_chr3"),
                dict(kind="link", a="D", b="E", span=[4, 5000, 5500, "50", "55"], ref="DE_chr4"),
            ]
            p_path.write_text("".join(json.dumps(r) + "\n" for r in recs), encoding="utf-8")
            b_path = tdir / "blocks.tsv"
            b_path.write_text("block\tperson\nb1\tA\nb1\tB\nb1\tC\nb2\tD\nb3\tE\n", encoding="utf-8")

            # Direct CLI enumeration
            out_dir = tdir / "out_enum"
            proc = subprocess.run(
                [sys.executable, "-B", "-m", "genetic_network", "concordance", str(p_path), "--out", str(out_dir)],
                check=True,
                capture_output=True,
                text=True,
            )
            summary = json.loads(proc.stdout.strip())
            self.assertEqual(summary["trios"], 2)
            self.assertTrue((out_dir / "trios.tsv").is_file())
            self.assertTrue((out_dir / "loci.tsv").is_file())
            self.assertTrue((out_dir / "participants.tsv").is_file())

            # CLI calibration with --blocks, --any-chrom-control, --movable-only
            out_cal = tdir / "out_cal"
            proc2 = subprocess.run(
                [
                    sys.executable, "-B", "-m", "genetic_network", "concordance", str(p_path),
                    "--blocks", str(b_path), "--minima", "4", "8", "--draws", "99", "--seed", "7",
                    "--movable-only", "--any-chrom-control", "--out", str(out_cal),
                ],
                check=True,
                capture_output=True,
                text=True,
            )
            cal_sum = json.loads(proc2.stdout.strip())
            self.assertEqual(cal_sum["mode"], "concordance_calibrate")
            self.assertEqual(cal_sum["trios"], 1)  # D, E are singleton blocks -> excluded by --movable-only
            with (out_cal / "sensitivity.tsv").open() as f:
                srows = list(csv.DictReader(f, delimiter="\t"))
            self.assertEqual([r["minimum_cm"] for r in srows], ["any_chrom", "4", "8"])

            # Invalid CLI flag combinations fail cleanly
            bad = subprocess.run(
                [sys.executable, "-B", "-m", "genetic_network", "concordance", str(p_path), "--movable-only"],
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(bad.returncode, 0)


if __name__ == "__main__":
    unittest.main()

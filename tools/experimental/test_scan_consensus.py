"""Unit tests for tools/experimental/scan_consensus.py."""
from __future__ import annotations

import csv
from hashlib import sha256
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import types
import unittest
from unittest import mock

import numpy as np

TOOLS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TOOLS_DIR.parents[1]
for p in (str(TOOLS_DIR), str(REPO_ROOT)):
    if p not in sys.path:
        sys.path.insert(0, p)

import scan_consensus as sc
from test_prescreen_global import _pack_dosages, _read_tsv


def _make_synthetic_map(n_chr1: int = 7200, n_chr2: int = 4800, seed: int = 101):
    """Build a 2-chromosome synthetic .snp map (chr1 & chr2, 60 cM, 60 Mb each, 60 SNPs/cM)."""
    rng = np.random.default_rng(seed)
    sub_cycle = [("C", "T"), ("A", "G"), ("A", "C"), ("A", "T"), ("C", "G"), ("G", "T")]
    lines: list[str] = []
    chroms, cms, bps, a1s, a2s, afs = [], [], [], [], [], []
    for c, nc in ((1, n_chr1), (2, n_chr2)):
        for k in range(nc):
            cm_val = (k + 1) * (60.0 / nc)
            bp_val = 1_000_000 + int(round((k + 1) * (60_000_000 / nc)))
            a1, a2 = sub_cycle[k % 6]
            lines.append(f"rs{c}_{k}\t{c}\t{cm_val / 100.0:.6f}\t{bp_val}\t{a1}\t{a2}\n")
            chroms.append(c)
            cms.append(cm_val)
            bps.append(bp_val)
            a1s.append(a1)
            a2s.append(a2)
            afs.append(float(rng.uniform(0.18, 0.82)))
    return (
        "".join(lines),
        np.asarray(chroms, dtype=np.int32),
        np.asarray(cms, dtype=np.float64),
        np.asarray(bps, dtype=np.int32),
        np.asarray(a1s, dtype="<U1"),
        np.asarray(a2s, dtype="<U1"),
        np.asarray(afs, dtype=np.float64),
    )


def _write_bundle(folder: Path, snp_text: str, rows: list[dict[str, str]], G: np.ndarray, fields: list[str]) -> Path:
    folder.mkdir(parents=True, exist_ok=True)
    snp_p = folder / "markers.snp"
    snp_p.write_text(snp_text, encoding="utf-8")
    snp_sha = sha256(snp_p.read_bytes()).hexdigest()
    packed = _pack_dosages(G)
    np.savez_compressed(
        folder / "panel.npz",
        genetic_id=np.asarray([r["genetic_id"] for r in rows], dtype=str),
        packed_mat=packed,
        snp_sha256=np.asarray(snp_sha),
    )
    with (folder / "panel.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return folder


def _build_fixture(root: Path, *, seed: int = 2026):
    """Build paired diploid carrier bundle + pseudo-haploid target bundle covering:
    - LOC_TRUE (chr1, 20..32 cM): diploid carriers C1, C2 share haplotype H_shared
      * CTRL_TRUE (is_ctrl=1, date=1200): pseudo-haploid control sharing H_shared across 20..32 cM
      * EARLIER_TRUE (is_ctrl=0, date=200): earlier-era target sharing H_shared across 20..32 cM
      * FORWARD_TRUE (is_ctrl=0, date=1600): later-era target sharing H_shared across 20..32 cM
      * SINGLE_CARRIER_OPP (is_ctrl=0, date=300): shares C1's OTHER copy (not C2's) across 20..32 cM
      * SHORT_ISLAND (is_ctrl=0, date=400): shares H_shared ONLY on a short 2.5 cM sub-island (20..22.5 cM)
    - LOC_COMMON (chr2, 20..30 cM): diploid carriers C1, C2 share H_common, which ALSO occurs in
      12 unrelated background profiles (common ancient haplotype block -> low rank specificity)
    - LOC_CONFLICT (chr2, 40..50 cM): C1 and C3 carry independent unrelated chromosomes -> carrier_conflicts
    """
    rng = np.random.default_rng(seed)
    snp_text, chrom, cm, bp, a1, a2, af = _make_synthetic_map(seed=seed + 17)
    m = len(af)

    def sample_hap() -> np.ndarray:
        return (rng.random(m) < af).astype(np.uint8)

    def pseudo_hap(h0: np.ndarray, h1: np.ndarray, missing_rate: float = 0.05) -> np.ndarray:
        pick = rng.integers(0, 2, size=m)
        out = np.where(np.where(pick == 0, h0, h1) == 1, 2, 0).astype(np.uint8)
        if missing_rate > 0:
            out[rng.random(m) < missing_rate] = 3
        return out

    # Shared haplotype segments
    loc_true_m = (chrom == 1) & (cm >= 20.0) & (cm <= 32.0)
    short_isl_m = (chrom == 1) & (cm >= 20.0) & (cm <= 22.5)
    loc_common_m = (chrom == 2) & (cm >= 20.0) & (cm <= 30.0)

    h_shared = sample_hap()
    h_c1_other = sample_hap()
    h_common = sample_hap()

    # Diploid carriers C1, C2, C3 (dated 1200 CE)
    c1_h0 = np.where(loc_true_m, h_shared, np.where(loc_common_m, h_common, sample_hap()))
    c1_h1 = np.where(loc_true_m, h_c1_other, sample_hap())
    c2_h0 = np.where(loc_true_m, h_shared, np.where(loc_common_m, h_common, sample_hap()))
    c2_h1 = sample_hap()
    c3_h0, c3_h1 = sample_hap(), sample_hap()

    dip_fields = ["genetic_id", "master_id", "role", "mean_ce"]
    dip_rows = [
        dict(genetic_id="C1", master_id="C1", role="PRIMARY", mean_ce="1200"),
        dict(genetic_id="C2", master_id="C2", role="PRIMARY", mean_ce="1200"),
        dict(genetic_id="C3", master_id="C3", role="PRIMARY", mean_ce="1200"),
    ]
    dip_G = np.vstack([
        (c1_h0 + c1_h1).astype(np.uint8),
        (c2_h0 + c2_h1).astype(np.uint8),
        (c3_h0 + c3_h1).astype(np.uint8),
    ])
    dip_dir = _write_bundle(root / "diploid_bundle", snp_text, dip_rows, dip_G, dip_fields)

    # Target pseudo-haploid bundle: carriers (pseudo-haploid copies for polarity test) + targets + 60 background
    targ_fields = ["genetic_id", "master_id", "role", "mean_ce", "is_ctrl", "site"]
    targ_rows: list[dict[str, str]] = []
    targ_G_list: list[np.ndarray] = []

    # Include C1 and C2 pseudo-haploid representations in target bundle too (must be excluded as members
    # AND used to verify carrier polarity concordance!)
    for gid, (h0, h1) in (("C1", (c1_h0, c1_h1)), ("C2", (c2_h0, c2_h1))):
        targ_rows.append(dict(genetic_id=gid, master_id=gid, role="PRIMARY", mean_ce="1200", is_ctrl="1", site="focal"))
        targ_G_list.append(pseudo_hap(h0, h1))

    # Built-in positive control (same era, shares H_shared on chr1:20..32)
    h0, h1 = np.where(loc_true_m, h_shared, sample_hap()), sample_hap()
    targ_rows.append(dict(genetic_id="CTRL_TRUE", master_id="CTRL_TRUE", role="PRIMARY", mean_ce="1200", is_ctrl="1", site="focal"))
    targ_G_list.append(pseudo_hap(h0, h1))

    # True earlier-era backward hit (200 CE, shares H_shared across full chr1:20..32)
    h0, h1 = np.where(loc_true_m, h_shared, sample_hap()), sample_hap()
    targ_rows.append(dict(genetic_id="EARLIER_TRUE", master_id="EARLIER_TRUE", role="PRIMARY", mean_ce="200", is_ctrl="0", site="ancient_a"))
    targ_G_list.append(pseudo_hap(h0, h1))

    # Forward post-medieval hit (1600 CE, shares H_shared across full chr1:20..32)
    h0, h1 = np.where(loc_true_m, h_shared, sample_hap()), sample_hap()
    targ_rows.append(dict(genetic_id="FORWARD_TRUE", master_id="FORWARD_TRUE", role="PRIMARY", mean_ce="1600", is_ctrl="0", site="modern_b"))
    targ_G_list.append(pseudo_hap(h0, h1))

    # Opposite-copy / single-carrier-only mimic (shares C1's OTHER copy h_c1_other, NOT h_shared!)
    h0, h1 = np.where(loc_true_m, h_c1_other, sample_hap()), sample_hap()
    targ_rows.append(dict(genetic_id="SINGLE_CARRIER_OPP", master_id="SINGLE_CARRIER_OPP", role="PRIMARY", mean_ce="300", is_ctrl="0", site="ancient_c"))
    targ_G_list.append(pseudo_hap(h0, h1))

    # Short 2.5 cM island mimic inside the 12 cM locus
    h0, h1 = np.where(short_isl_m, h_shared, sample_hap()), sample_hap()
    targ_rows.append(dict(genetic_id="SHORT_ISLAND", master_id="SHORT_ISLAND", role="PRIMARY", mean_ce="400", is_ctrl="0", site="ancient_d"))
    targ_G_list.append(pseudo_hap(h0, h1))

    # 12 unrelated profiles carrying the common chr2:20..30 background haplotype block
    for i in range(12):
        gid = f"BG_COMMON_{i:02d}"
        h0, h1 = np.where(loc_common_m, h_common, sample_hap()), sample_hap()
        targ_rows.append(dict(genetic_id=gid, master_id=gid, role="PRIMARY", mean_ce=str(-500 + i * 100), is_ctrl="0", site="widespread"))
        targ_G_list.append(pseudo_hap(h0, h1))

    # 48 purely unrelated background profiles
    for i in range(48):
        gid = f"BG_{i:02d}"
        targ_rows.append(dict(genetic_id=gid, master_id=gid, role="PRIMARY", mean_ce=str(-200 + i * 30), is_ctrl="0", site="bg"))
        targ_G_list.append(pseudo_hap(sample_hap(), sample_hap()))

    targ_G = np.vstack(targ_G_list)
    targ_dir = _write_bundle(root / "target_bundle", snp_text, targ_rows, targ_G, targ_fields)

    loci_p = root / "loci.tsv"
    loci_p.write_text(
        "locus_id\tsource\tchrom\tstart_cm\tend_cm\tmembers\n"
        "LOC_TRUE\tsynth\t1\t20.0\t32.0\tC1,C2\n"
        "LOC_COMMON\tsynth\t2\t20.0\t30.0\tC1,C2\n"
        "LOC_CONFLICT\tsynth\t2\t40.0\t50.0\tC1,C3\n",
        encoding="utf-8",
    )
    return targ_dir, dip_dir, loci_p, (chrom, cm, bp, a1, a2, dip_G)


class ScanConsensusTests(unittest.TestCase):
    def test_end_to_end_diploid_bundle_scan_continuity_and_specificity(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            targ_dir, dip_dir, loci_p, _ = _build_fixture(root)
            out_dir = root / "out_all"
            rc = sc.main([
                "--bundle", str(targ_dir),
                "--diploid-bundle", str(dip_dir),
                "--loci", str(loci_p),
                "--control-col", "is_ctrl=1",
                "--date-col", "mean_ce",
                "--meta-cols", "site,mean_ce",
                "--out", str(out_dir),
            ])
            self.assertEqual(rc, 0)

            loci_sum = {r["locus_id"]: r for r in _read_tsv(out_dir / "loci_summary.tsv")}
            self.assertEqual(loci_sum["LOC_TRUE"]["template_ok"], "1")
            self.assertEqual(loci_sum["LOC_COMMON"]["template_ok"], "1")
            # Unrelated carriers C1 x C3 fail single-copy carrier conflict gate
            self.assertEqual(loci_sum["LOC_CONFLICT"]["template_ok"], "0")
            self.assertIn("carrier_conflicts", loci_sum["LOC_CONFLICT"]["fail_reason"])

            hits = _read_tsv(out_dir / "hits.tsv")
            by_key = {(r["locus_id"], r["target_id"]): r for r in hits}

            # Defining carriers C1, C2 must never appear as hits
            self.assertNotIn(("LOC_TRUE", "C1"), by_key)
            self.assertNotIn(("LOC_TRUE", "C2"), by_key)

            # Built-in control, earlier-era target, and forward target all recover as continuous_all_carrier
            for tid, role, direction in (
                ("CTRL_TRUE", "control", "contemporaneous"),
                ("EARLIER_TRUE", "candidate", "backward"),
                ("FORWARD_TRUE", "candidate", "forward"),
            ):
                self.assertIn(("LOC_TRUE", tid), by_key)
                row = by_key[("LOC_TRUE", tid)]
                self.assertEqual(row["target_role"], role)
                self.assertEqual(row["direction"], direction)
                self.assertEqual(row["continuity_flag"], "continuous_all_carrier")
                self.assertIn(row["oh_tier"], ("low_oh", "borderline_oh"))
                self.assertLess(float(row["worst_oh_ratio_all"]), 0.65)
                self.assertLess(float(row["worst_oh_ratio_tv"]), 0.65)
                self.assertGreaterEqual(float(row["frac_bins_low"]), 0.75)
                self.assertGreaterEqual(float(row["min_hmm_all_cm"]), 8.4)
                self.assertGreaterEqual(float(row["min_hmm_tv_cm"]), 4.8)

            # Specificity: EARLIER_TRUE ranks in top 3 across the entire collection and top 2 non-controls
            earlier = by_key[("LOC_TRUE", "EARLIER_TRUE")]
            self.assertLessEqual(int(earlier["collection_rank_z"]), 3)
            self.assertLessEqual(int(earlier["collection_rank_nonctrl_z"]), 2)
            self.assertEqual(earlier["meta_site"], "ancient_a")

            # Opposite-copy mimic and short 2.5 cM island must NOT pass as continuous_all_carrier
            for bad_tid in ("SINGLE_CARRIER_OPP", "SHORT_ISLAND"):
                if ("LOC_TRUE", bad_tid) in by_key:
                    self.assertNotEqual(by_key[("LOC_TRUE", bad_tid)]["continuity_flag"], "continuous_all_carrier")

            # Common haplotype block exposes multiple widespread background hits in specificity.tsv
            spec = _read_tsv(out_dir / "specificity.tsv")
            common_spec = [r for r in spec if r["locus_id"] == "LOC_COMMON"]
            self.assertGreaterEqual(len(common_spec), 12)
            top12_ids = {r["target_id"] for r in common_spec[:12]}
            self.assertGreaterEqual(sum(1 for x in top12_ids if x.startswith("BG_COMMON_")), 10)

            # Polarity audit ran automatically for carriers present in both bundles
            manifest = _read_tsv(out_dir / "scan_manifest.tsv")
            pol_rows = [r for r in manifest if r["kind"] == "polarity_audit"]
            self.assertGreaterEqual(len(pol_rows), 2)

            # Re-run with --direction backward: keeps EARLIER_TRUE, excludes CTRL_TRUE and FORWARD_TRUE
            out_back = root / "out_back"
            rc2 = sc.main([
                "--bundle", str(targ_dir),
                "--diploid-bundle", str(dip_dir),
                "--loci", str(loci_p),
                "--control-col", "is_ctrl=1",
                "--date-col", "mean_ce",
                "--direction", "backward",
                "--out", str(out_back),
            ])
            self.assertEqual(rc2, 0)
            back_hits = {(r["locus_id"], r["target_id"]) for r in _read_tsv(out_back / "hits.tsv")}
            self.assertIn(("LOC_TRUE", "EARLIER_TRUE"), back_hits)
            self.assertNotIn(("LOC_TRUE", "FORWARD_TRUE"), back_hits)
            self.assertNotIn(("LOC_TRUE", "CTRL_TRUE"), back_hits)

    def test_self_bundle_diploid_targets_and_inline_locus_spec(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            rng = np.random.default_rng(303)
            snp_text, chrom, cm, bp, _, _, af = _make_synthetic_map(n_chr1=4200, n_chr2=600, seed=320)
            m = len(af)

            def hap():
                return (rng.random(m) < af).astype(np.uint8)

            loc_m = (chrom == 1) & (cm >= 15.0) & (cm <= 27.0)
            h_shared = hap()
            fields = ["genetic_id", "master_id", "role", "pop"]
            rows = []
            G_list = []

            for gid, share in (("D1", True), ("D2", True), ("D_MATCH", True)):
                h0 = np.where(loc_m, h_shared, hap()) if share else hap()
                h1 = hap()
                rows.append(dict(genetic_id=gid, master_id=gid, role="PRIMARY", pop="focal"))
                G_list.append((h0 + h1).astype(np.uint8))
            for i in range(30):
                gid = f"REF_{i:02d}"
                rows.append(dict(genetic_id=gid, master_id=gid, role="PRIMARY", pop="ref"))
                G_list.append((hap() + hap()).astype(np.uint8))

            bundle = _write_bundle(root / "dip_self", snp_text, rows, np.vstack(G_list), fields)
            out_dir = root / "out_self"
            rc = sc.main([
                "--bundle", str(bundle),
                "--locus", "INLINE_L1:chr1:15.0-27.0cm:D1,D2",
                "--locus", "INLINE_L1_DUP:1:16000000-28000000bp:D2,D1",
                "--af-col", "pop=ref",
                "--out", str(out_dir),
            ])
            self.assertEqual(rc, 0)
            hits = {(r["locus_id"], r["target_id"]): r for r in _read_tsv(out_dir / "hits.tsv")}
            self.assertIn(("INLINE_L1", "D_MATCH"), hits)
            dm = hits[("INLINE_L1", "D_MATCH")]
            # Diploid IBD1 target has zero opposite homozygotes inside the shared locus!
            self.assertEqual(float(dm["in_oh_pct"]), 0.0)
            self.assertEqual(dm["oh_tier"], "low_oh")
            self.assertEqual(dm["continuity_flag"], "continuous_all_carrier")
            self.assertEqual(int(dm["collection_rank_z"]), 1)

    def test_fail_closed_guardrails(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            targ_dir, dip_dir, loci_p, _ = _build_fixture(root)

            # 1. Passing pseudo-haploid target bundle as diploid carrier source must fail closed
            with self.assertRaisesRegex(ValueError, "heterozygote fraction"):
                sc.main([
                    "--bundle", str(targ_dir),
                    "--locus", "L1:1:20.0-32.0cm:C1,C2",
                    "--out", str(root / "fail_no_het"),
                ])

            # 2. Fewer than 2 distinct carriers must fail closed
            with self.assertRaisesRegex(ValueError, ">= 2 distinct diploid carriers"):
                sc.main([
                    "--bundle", str(targ_dir),
                    "--diploid-bundle", str(dip_dir),
                    "--locus", "L1:1:20.0-32.0cm:C1,C1",
                    "--out", str(root / "fail_one_mem"),
                ])

            # 3. Missing carrier in diploid bundle must fail closed
            with self.assertRaisesRegex(ValueError, "missing from diploid bundle"):
                sc.main([
                    "--bundle", str(targ_dir),
                    "--diploid-bundle", str(dip_dir),
                    "--locus", "L1:1:20.0-32.0cm:C1,MISSING_ID",
                    "--out", str(root / "fail_missing"),
                ])

            # 4. --direction backward without --date-col must fail closed
            with self.assertRaisesRegex(ValueError, "requires --date-col"):
                sc.main([
                    "--bundle", str(targ_dir),
                    "--diploid-bundle", str(dip_dir),
                    "--loci", str(loci_p),
                    "--direction", "backward",
                    "--out", str(root / "fail_dir"),
                ])

            # 5. Mismatched markers.snp between --bundle and --diploid-bundle must fail closed
            bad_dip = root / "bad_dip"
            bad_dip.mkdir()
            (bad_dip / "panel.tsv").write_bytes((dip_dir / "panel.tsv").read_bytes())
            (bad_dip / "panel.npz").write_bytes((dip_dir / "panel.npz").read_bytes())
            # Mutate one SNP rsID to alter SHA-256 and re-save snp_sha256 in panel.npz
            mut_snp = (dip_dir / "markers.snp").read_text(encoding="utf-8").replace("rs1_0\t", "rs1_0_alt\t", 1)
            (bad_dip / "markers.snp").write_text(mut_snp, encoding="utf-8")
            with np.load(dip_dir / "panel.npz", allow_pickle=False) as z:
                np.savez_compressed(
                    bad_dip / "panel.npz",
                    genetic_id=z["genetic_id"],
                    packed_mat=z["packed_mat"],
                    snp_sha256=np.asarray(sha256(mut_snp.encode("utf-8")).hexdigest()),
                )
            with self.assertRaisesRegex(ValueError, "markers.snp SHA-256 does not match"):
                sc.main([
                    "--bundle", str(targ_dir),
                    "--diploid-bundle", str(bad_dip),
                    "--loci", str(loci_p),
                    "--out", str(root / "fail_snp"),
                ])

            # 6. Flipped A1/A2 polarity in diploid bundle must fail closed during polarity audit
            inv_dip = root / "inv_dip"
            inv_dip.mkdir()
            (inv_dip / "panel.tsv").write_bytes((dip_dir / "panel.tsv").read_bytes())
            (inv_dip / "markers.snp").write_bytes((dip_dir / "markers.snp").read_bytes())
            with np.load(dip_dir / "panel.npz", allow_pickle=False) as z:
                # Invert codes 0 <-> 2 while preserving 1 and 3
                pmat = z["packed_mat"]
                lut_inv = np.array([2, 1, 0, 3], dtype=np.uint8)
                n_ind = pmat.shape[0]
                m_tot = len((dip_dir / "markers.snp").read_text(encoding="utf-8").splitlines())
                raw = sc.unpack_subset(pmat, np.arange(n_ind, dtype=np.int32), np.arange(m_tot, dtype=np.int64))
                inv_raw = lut_inv[raw]
                np.savez_compressed(
                    inv_dip / "panel.npz",
                    genetic_id=z["genetic_id"],
                    packed_mat=_pack_dosages(inv_raw),
                    snp_sha256=z["snp_sha256"],
                )
            with self.assertRaisesRegex(ValueError, "Polarity mismatch"):
                sc.main([
                    "--bundle", str(targ_dir),
                    "--diploid-bundle", str(inv_dip),
                    "--loci", str(loci_p),
                    "--out", str(root / "fail_pol"),
                ])

    def test_optional_h5_diploid_source_and_alignment(self):
        # 1. Verify clean actionable error when h5py is unavailable
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            targ_dir, _, loci_p, _ = _build_fixture(root)
            with mock.patch.dict(sys.modules, {"h5py": None}):
                with self.assertRaisesRegex(RuntimeError, "requires h5py"):
                    sc.main([
                        "--bundle", str(targ_dir),
                        "--diploid-h5-dir", str(root),
                        "--loci", str(loci_p),
                        "--out", str(root / "fail_noh5"),
                    ])

        # 2. Test full HDF5 alignment, REF/ALT flip harmonization, duplicate-bp dropping,
        #    GP < 0.99 masking, --id-alias, and polarity-mismatch fail-closed (using a
        #    minimal fake h5py module if real h5py is not installed).
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            targ_dir, _, _, (chrom, _cm, bp, a1, a2, dip_G) = _build_fixture(root)
            h5_dir = root / "h5"
            h5_dir.mkdir()

            c1_m = chrom == 1
            pos1 = bp[c1_m]
            a1_1 = a1[c1_m]
            a2_1 = a2[c1_m]
            n1 = len(pos1)
            # Even sites: REF=A1, ALT=A2 (must flip 2 - gt_alt); Odd sites: REF=A2, ALT=A1 (direct)
            ref1 = np.where(np.arange(n1) % 2 == 0, a1_1, a2_1)
            alt1 = np.where(np.arange(n1) % 2 == 0, a2_1, a1_1)
            g1 = dip_G[:, c1_m]  # (3, n1), dosage of A1
            gt_alt = np.where((np.arange(n1) % 2 == 0)[None, :], 2 - g1, g1)  # (3, n1)

            # Append a duplicate physical position at the end to verify duplicate-bp dropping
            pos_ext = np.append(pos1, pos1[0])
            ref_ext = np.append(ref1, ref1[0])
            alt_ext = np.append(alt1, alt1[0])
            gp = np.zeros((n1 + 1, 3, 3), dtype=np.float32)
            for si in range(3):
                gp[:n1, si, :] = 0.0005
                gp[np.arange(n1), si, gt_alt[si]] = 0.999
                gp[n1, si, gt_alt[si, 0]] = 0.999
            # Mask 10 early sites below GP threshold to verify GP filtering
            gp[1:11, :, :] = np.array([0.4, 0.4, 0.2], dtype=np.float32)

            h5_file = h5_dir / "ch1.h5"
            h5_file.write_bytes(b"synthetic-h5-ch1")
            datasets = {
                "samples": np.array([b"C1_H5", b"C2_H5", b"C3_H5"]),
                "variants/POS": pos_ext,
                "variants/REF": np.array([x.encode() for x in ref_ext]),
                "variants/ALT": np.array([x.encode() for x in alt_ext]),
                "calldata/GP": gp,
            }

            class _FakeFile:
                def __init__(self, store):
                    self._store = store

                def __enter__(self):
                    return self

                def __exit__(self, *exc):
                    return False

                def __getitem__(self, key):
                    return self._store[key]

            fake_h5 = types.SimpleNamespace(File=lambda path, mode="r": _FakeFile(datasets))

            alias_p = root / "alias.tsv"
            alias_p.write_text("panel_id\tdiploid_id\nC1\tC1_H5\nC2\tC2_H5\n", encoding="utf-8")

            out_h5 = root / "out_h5"
            with mock.patch.dict(sys.modules, {"h5py": fake_h5}):
                rc = sc.main([
                    "--bundle", str(targ_dir),
                    "--diploid-h5-dir", str(h5_dir),
                    "--id-alias", str(alias_p),
                    "--locus", "LOC_H5:1:20.0-32.0cm:C1,C2",
                    "--date-col", "mean_ce",
                    "--out", str(out_h5),
                ])
            self.assertEqual(rc, 0)
            hits = {(r["locus_id"], r["target_id"]): r for r in _read_tsv(out_h5 / "hits.tsv")}
            self.assertIn(("LOC_H5", "EARLIER_TRUE"), hits)
            self.assertEqual(hits[("LOC_H5", "EARLIER_TRUE")]["continuity_flag"], "continuous_all_carrier")
            self.assertEqual(hits[("LOC_H5", "EARLIER_TRUE")]["direction"], "backward")

            # Verify polarity check fails closed if GP encodes inverted alleles relative to REF/ALT
            gp_inv = gp[:, :, ::-1].copy()
            datasets_inv = dict(datasets, **{"calldata/GP": gp_inv})
            fake_h5_inv = types.SimpleNamespace(File=lambda path, mode="r": _FakeFile(datasets_inv))
            with mock.patch.dict(sys.modules, {"h5py": fake_h5_inv}):
                with self.assertRaisesRegex(ValueError, "Polarity mismatch"):
                    sc.main([
                        "--bundle", str(targ_dir),
                        "--diploid-h5-dir", str(h5_dir),
                        "--id-alias", str(alias_p),
                        "--locus", "LOC_H5:1:20.0-32.0cm:C1,C2",
                        "--out", str(root / "out_h5_inv"),
                    ])

    def test_sub_8cm_locus_dedup_nonforward_and_determinism(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            rng = np.random.default_rng(404)
            snp_text, chrom, cm, _bp, _, _, af = _make_synthetic_map(n_chr1=7200, n_chr2=600, seed=421)
            m = len(af)

            def hap():
                return (rng.random(m) < af).astype(np.uint8)

            def pseudo_hap(h0, h1):
                pick = rng.integers(0, 2, size=m)
                return np.where(np.where(pick == 0, h0, h1) == 1, 2, 0).astype(np.uint8)

            # 6.0 cM shared locus (sub-12 cM regime)
            loc_m = (chrom == 1) & (cm >= 24.0) & (cm <= 30.0)
            h_sub = hap()

            c1_h0, c1_h1 = np.where(loc_m, h_sub, hap()), hap()
            c2_h0, c2_h1 = np.where(loc_m, h_sub, hap()), hap()
            dip_dir = _write_bundle(
                root / "dip",
                snp_text,
                [
                    dict(genetic_id="D1", master_id="D1", role="PRIMARY", mean_ce="500"),
                    dict(genetic_id="D2", master_id="D2", role="PRIMARY", mean_ce="500"),
                ],
                np.vstack([(c1_h0 + c1_h1).astype(np.uint8), (c2_h0 + c2_h1).astype(np.uint8)]),
                ["genetic_id", "master_id", "role", "mean_ce"],
            )

            t_rows, t_G = [], []
            for gid, dt, share in (("OLD_HIT", "-300", True), ("PEER_HIT", "500", True), ("LATE_HIT", "900", True)):
                h0 = np.where(loc_m, h_sub, hap()) if share else hap()
                t_rows.append(dict(genetic_id=gid, master_id=gid, role="PRIMARY", mean_ce=dt))
                t_G.append(pseudo_hap(h0, hap()))
            for i in range(40):
                gid = f"U_{i:02d}"
                t_rows.append(dict(genetic_id=gid, master_id=gid, role="PRIMARY", mean_ce=str(-400 + i * 25)))
                t_G.append(pseudo_hap(hap(), hap()))
            targ_dir = _write_bundle(
                root / "targ", snp_text, t_rows, np.vstack(t_G),
                ["genetic_id", "master_id", "role", "mean_ce"],
            )

            ctrl_ids = root / "ctrl.txt"
            ctrl_ids.write_text("PEER_HIT\n", encoding="utf-8")

            def run_once(out_p: Path):
                return sc.main([
                    "--bundle", str(targ_dir),
                    "--diploid-bundle", str(dip_dir),
                    "--locus", "SUB6:1:24.0-30.0cm:D1,D2",
                    "--locus", "SUB6_DUP:1:24.0-30.0cm:D2,D1",
                    "--dedup-bp", "100000",
                    "--control-ids", str(ctrl_ids),
                    "--date-col", "mean_ce",
                    "--direction", "nonforward",
                    "--out", str(out_p),
                ])

            out1, out2 = root / "run1", root / "run2"
            self.assertEqual(run_once(out1), 0)
            self.assertEqual(run_once(out2), 0)

            # Deduplication retains only 1 locus
            lsum = _read_tsv(out1 / "loci_summary.tsv")
            self.assertEqual(len(lsum), 1)
            self.assertEqual(lsum[0]["locus_id"], "SUB6")
            self.assertEqual(lsum[0]["template_ok"], "1")

            # nonforward keeps OLD_HIT (backward) and PEER_HIT (contemporaneous control), drops LATE_HIT (forward)
            hits = {r["target_id"]: r for r in _read_tsv(out1 / "hits.tsv")}
            self.assertIn("OLD_HIT", hits)
            self.assertIn("PEER_HIT", hits)
            self.assertNotIn("LATE_HIT", hits)
            self.assertEqual(hits["OLD_HIT"]["continuity_flag"], "continuous_all_carrier")
            self.assertEqual(hits["OLD_HIT"]["direction"], "backward")
            self.assertEqual(hits["OLD_HIT"]["date_delta"], "-800.0")
            self.assertEqual(hits["PEER_HIT"]["target_role"], "control")

            # Deterministic outputs across repeated runs
            for fname in ("loci_summary.tsv", "hits.tsv", "specificity.tsv"):
                self.assertEqual((out1 / fname).read_bytes(), (out2 / fname).read_bytes())


if __name__ == "__main__":
    unittest.main()

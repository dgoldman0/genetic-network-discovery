"""Unit tests for tools/experimental/stage2_validate.py."""
from __future__ import annotations

import csv
from hashlib import sha256
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

TOOLS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TOOLS_DIR.parents[1]
for p in (str(TOOLS_DIR), str(REPO_ROOT)):
    if p not in sys.path:
        sys.path.insert(0, p)

import prescreen_global as pg
import stage2_validate as legacy_stage2
from tools import stage2_validate as s2
from test_prescreen_global import _pack_dosages, _read_tsv


def _write_ibd_bundle(folder: Path, *, seed: int = 77) -> Path:
    """Build a 22-autosome structured bundle with:
    - pop1 (26 profiles, including one damage-flagged profile tv_only_guard=1 and one excluded relative)
    - pop2 (20 divergent profiles)
    - REL_A x REL_B (pop1): shares one intact 40 cM IBD1 haplotype on chr1 (20..60 cM) across all 6 sub classes
    - UNREL_A x UNREL_B (pop1): unrelated control pair
    """
    folder.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)

    # Chr 1 at ~36 sites/cM (~1,440 TVs inside the 60 cM IBD1 tract); Chr 2..22: 140 sites each
    chr_counts = {1: 3600}
    for c in range(2, 23):
        chr_counts[c] = 140
    m_total = sum(chr_counts.values())

    sub_cycle = [("C", "T"), ("A", "G"), ("A", "C"), ("A", "T"), ("C", "G"), ("G", "T")]
    snp_lines = []
    p1 = np.empty(m_total, dtype=np.float64)
    p2 = np.empty(m_total, dtype=np.float64)
    chrom_arr = np.empty(m_total, dtype=np.int16)
    cm_arr = np.empty(m_total, dtype=np.float64)

    idx = 0
    for c in range(1, 23):
        nc = chr_counts[c]
        bp_base = 40_000_000 if c in (6, 8) else 100_000
        for k in range(nc):
            cm_val = (k + 1) * (100.0 / nc)
            bp = bp_base + k * 40_000
            a1, a2 = sub_cycle[k % 6]
            snp_lines.append(f"rs{c}_{k}\t{c}\t{cm_val / 100.0:.6f}\t{bp}\t{a1}\t{a2}\n")
            base = rng.uniform(0.25, 0.75)
            p1[idx] = np.clip(base + rng.normal(0, 0.14), 0.10, 0.90)
            p2[idx] = np.clip(base + rng.normal(0, 0.14), 0.10, 0.90)
            chrom_arr[idx] = c
            cm_arr[idx] = cm_val
            idx += 1

    snp_p = folder / "markers.snp"
    snp_p.write_text("".join(snp_lines), encoding="utf-8")
    snp_sha = sha256(snp_p.read_bytes()).hexdigest()

    def sample_diploid(af: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return (rng.random(len(af)) < af).astype(np.uint8), (rng.random(len(af)) < af).astype(np.uint8)

    def pseudo_hap(h0: np.ndarray, h1: np.ndarray) -> np.ndarray:
        pick = rng.integers(0, 2, size=len(h0))
        return np.where(np.where(pick == 0, h0, h1) == 1, 2, 0).astype(np.uint8)

    rows = []
    G_list = []

    # 32 clean pop1 peers + 1 damage-flagged peer
    for i in range(32):
        h0, h1 = sample_diploid(p1)
        gid = f"P1_{i:02d}"
        rows.append(dict(genetic_id=gid, master_id=gid, role="PRIMARY", tv_only_guard="0", group="pop1"))
        G_list.append(pseudo_hap(h0, h1))
    h0, h1 = sample_diploid(p1)
    rows.append(dict(genetic_id="P1_MINUS", master_id="P1_MINUS", role="PRIMARY", tv_only_guard="1", group="pop1"))
    G_list.append(pseudo_hap(h0, h1))

    # 20 divergent pop2 peers
    for i in range(20):
        h0, h1 = sample_diploid(p2)
        gid = f"P2_{i:02d}"
        rows.append(dict(genetic_id=gid, master_id=gid, role="PRIMARY", tv_only_guard="0", group="pop2"))
        G_list.append(pseudo_hap(h0, h1))

    # Target IBD1 pair: share identical haplotype on chr1 [15, 75] cM (60 cM) AND chr2 [20, 60] cM (40 cM)
    # Using exact shared allele draw on the tract so pseudo-haploid 0.75*e0 pHMM gets strong signal across all 4 passes
    ibd_mask = ((chrom_arr == 1) & (cm_arr >= 15.0) & (cm_arr <= 75.0)) | (
        (chrom_arr == 2) & (cm_arr >= 20.0) & (cm_arr <= 60.0)
    )
    ha0, ha1 = sample_diploid(p1)
    hb0, hb1 = sample_diploid(p1)
    hb0 = np.where(ibd_mask, ha0, hb0)
    # On chr1+chr2 IBD1 region, both endpoints carry ha0 on copy 0 -> 25% of sites sample ha0 in both (0.75*e0 mismatch)
    rows.append(dict(genetic_id="REL_A", master_id="REL_A", role="PRIMARY", tv_only_guard="0", group="pop1"))
    G_list.append(pseudo_hap(ha0, ha1))
    rows.append(dict(genetic_id="REL_B", master_id="REL_B", role="PRIMARY", tv_only_guard="0", group="pop1"))
    G_list.append(pseudo_hap(hb0, hb1))

    # Unrelated pop1 control pair
    hu0, hu1 = sample_diploid(p1)
    hv0, hv1 = sample_diploid(p1)
    rows.append(dict(genetic_id="UNREL_A", master_id="UNREL_A", role="PRIMARY", tv_only_guard="0", group="pop1"))
    G_list.append(pseudo_hap(hu0, hu1))
    rows.append(dict(genetic_id="UNREL_B", master_id="UNREL_B", role="PRIMARY", tv_only_guard="0", group="pop1"))
    G_list.append(pseudo_hap(hv0, hv1))

    G_mat = np.vstack(G_list)
    packed = _pack_dosages(G_mat)
    np.savez_compressed(
        folder / "panel.npz",
        genetic_id=np.asarray([r["genetic_id"] for r in rows], dtype=str),
        packed_mat=packed,
        snp_sha256=np.asarray(snp_sha),
    )
    with (folder / "panel.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["genetic_id", "master_id", "role", "tv_only_guard", "group"],
                           delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return folder


class Stage2ValidateTests(unittest.TestCase):
    def test_nearest_peer_4way_phmm_null_and_substitution_audit(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            bundle = _write_ibd_bundle(root / "bundle")

            # First build embedding via prescreen_global.py
            pre_out = root / "prescreen"
            pg.main([
                "--bundle", str(bundle),
                "--out", str(pre_out),
                "--rank", "3",
                "--min-ov-all", "1000",
                "--min-ov-tv", "400",
            ])

            # Exclude P1_00 from REL_A's peer pool explicitly
            excl_p = root / "excl.tsv"
            excl_p.write_text("a\tb\nREL_A\tP1_00\n", encoding="utf-8")

            out = root / "stage2"
            rc = s2.main([
                "--bundle", str(bundle),
                "--embedding", str(pre_out / "embedding.npz"),
                "--pair", "REL_A", "REL_B",
                "--pair", "UNREL_A", "UNREL_B",
                "--window", "1:20.0-70.0",
                "--exclude-pairs", str(excl_p),
                "--peer-k", "30",
                "--peer-min-snps", "2000",
                "--peer-exclude-col", "tv_only_guard=1",
                "--null-peers", "15",
                "--min-cm", "8.0",
                "--out", str(out),
            ])
            self.assertEqual(rc, 0)

            summary = {(r["a"], r["b"]): r for r in _read_tsv(out / "validation_summary.tsv")}
            rel = summary["REL_A", "REL_B"]
            unrel = summary["UNREL_A", "UNREL_B"]

            # Peer selection respects tv_only_guard=1 and excl.tsv, and picks same-population pop1 peers first
            self.assertIn({"key": "peer_ratios", "value": "adjusted"},
                          _read_tsv(out / "stage2_manifest.tsv"))
            peers = _read_tsv(out / "peers.tsv")
            rel_peers = [r["peer_id"] for r in peers if (r["a"], r["b"]) == ("REL_A", "REL_B")]
            self.assertEqual(len(rel_peers), 30)
            self.assertNotIn("P1_MINUS", rel_peers)
            self.assertNotIn("P1_00", rel_peers)
            self.assertTrue(all(p.startswith("P1_") or p.startswith("UNREL_") for p in rel_peers))

            # True IBD1 pair recovers chr1 tract in 4-way pHMM and beats unrelated null intervals
            self.assertGreaterEqual(int(rel["n_tracts_4way"]), 1)
            self.assertGreater(float(rel["longest_4way_cm"]), 20.0)
            self.assertGreaterEqual(int(rel["zero_null_tracts_all"]), 1)
            self.assertGreaterEqual(int(rel["common_4way_sub_both6"]), 4)
            # Unrelated pair has 0 4-way tracts
            self.assertEqual(int(unrel["n_tracts_4way"]), 0)

            # Manual window audit present for both pairs; REL_A x REL_B beats all null intervals on chr1:20-70
            tracts = _read_tsv(out / "tracts.tsv")
            manual_rel = [r for r in tracts if r["source"] == "manual_window" and r["a"] == "REL_A"]
            self.assertEqual(len(manual_rel), 1)
            self.assertEqual(int(manual_rel[0]["null_le_pair_all"]), 0)
            self.assertEqual(int(manual_rel[0]["null_n_all"]), 30 + 105)  # 2*15 ep + 15*14/2 pp = 135

    def test_compact_embedding_requires_explicit_raw_peer_choice(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            bundle = _write_ibd_bundle(root / "bundle")
            pg.run(pg.PrescreenOptions(bundle=bundle, out=root / "fit", rank=3,
                                       min_ov_all=1000, min_ov_tv=400))
            compact = root / "compact.npz"
            with np.load(root / "fit/embedding.npz", allow_pickle=False) as z:
                np.savez(compact, **{k: z[k] for k in z.files if k != "r_all"})
                np.savez(root / "short.npz", **{k: z[k] for k in z.files if k != "r_all"},
                         r_all=z["r_all"][:-1])
            args = ["--bundle", str(bundle), "--pair", "REL_A", "REL_B",
                    "--peer-min-snps", "2000", "--peer-exclude-col", "tv_only_guard=1"]
            with self.assertRaisesRegex(ValueError, "square r_all"):
                s2.main([*args, "--embedding", str(root / "short.npz"), "--out", str(root / "bad")])
            args += ["--embedding", str(compact)]
            with self.assertRaisesRegex(ValueError, "--save-ratio-matrix"):
                s2.main([*args, "--out", str(root / "bad")])
            self.assertFalse((root / "bad").exists())
            s2.main([*args, "--peer-ratios", "raw", "--out", str(root / "raw")])
            self.assertIs(legacy_stage2.select_nearest_peers, s2.select_nearest_peers)
            with self.assertWarnsRegex(RuntimeWarning, "Using raw mismatch ratios"):
                legacy_stage2.main([*args, "--out", str(root / "imported")])
            legacy = subprocess.run([sys.executable, "-B", TOOLS_DIR / "stage2_validate.py",
                                     *args, "--out", str(root / "old")], check=True,
                                    cwd=root, capture_output=True, text=True)
            self.assertIn("Using raw mismatch ratios", legacy.stderr)
            for name in ("peers.tsv", "validation_summary.tsv", "tracts.tsv"):
                for folder in ("old", "imported"):
                    self.assertEqual((root / folder / name).read_bytes(), (root / "raw" / name).read_bytes())
            for folder in ("old", "raw"):
                manifest = _read_tsv(root / folder / "stage2_manifest.tsv")
                self.assertIn({"key": "peer_ratios", "value": "raw"}, manifest)

    def test_optional_pedigree_model_and_genetic_kinship_hooks(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            bundle = _write_ibd_bundle(root / "bundle", seed=88)
            out = root / "stage2_opt"
            rc = s2.main([
                "--bundle", str(bundle),
                "--pair", "REL_A", "REL_B",
                "--pair", "UNREL_A", "UNREL_B",
                "--rank", "3",
                "--peer-k", "28",
                "--peer-min-snps", "2000",
                "--peer-exclude-col", "tv_only_guard=1",
                "--null-peers", "10",
                "--with-pedigree-model",
                "--with-genetic-kinship",
                "--loco",
                "--out", str(out),
            ])
            self.assertEqual(rc, 0)
            summary = {(r["a"], r["b"]): r for r in _read_tsv(out / "validation_summary.tsv")}
            rel = summary["REL_A", "REL_B"]
            unrel = summary["UNREL_A", "UNREL_B"]
            self.assertGreater(float(rel["pm_all_total12"]), 20.0)
            self.assertNotEqual(rel["gk_best_all"], "unrelated")
            self.assertGreater(float(rel["gk_llr_all"]), 5.0)
            self.assertEqual(unrel["gk_best_all"], "unrelated")
            self.assertTrue(rel["loco_all"].endswith("/22"))


if __name__ == "__main__":
    unittest.main()

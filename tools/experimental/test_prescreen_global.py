"""Unit tests for tools/experimental/prescreen_global.py."""
from __future__ import annotations

import csv
from hashlib import sha256
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

TOOLS_DIR = Path(__file__).resolve().parent
if str(TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(TOOLS_DIR))

import prescreen_global as pg
import prescreen_cuda
import prescreen_gpu
import prescreen_rocm


def _pack_dosages(G: np.ndarray) -> np.ndarray:
    """Pack (N, M) codes {0=hom0, 1=het, 2=hom1, 3=missing} into MSB-first 2-bit bytes."""
    n, m = G.shape
    width = (m + 3) // 4
    out = np.full((n, width), 0xFF, dtype=np.uint8)
    for j in range(m):
        byte_i, shift = j >> 2, 6 - 2 * (j & 3)
        out[:, byte_i] &= ~(np.uint8(3) << shift)
        out[:, byte_i] |= (G[:, j].astype(np.uint8) & 3) << shift
    return out


def _write_synthetic_bundle(
    folder: Path,
    *,
    n_pop1: int = 18,
    n_pop2: int = 18,
    markers_per_chr: int = 160,
    mixed_density: bool = False,
    seed: int = 123,
) -> tuple[Path, str, str, str, str]:
    """Build a synthetic 22-autosome structured bundle with:
    - two divergent populations (pop1, pop2)
    - one true duplicate skeleton (DUP_A x DUP_B, across pop1/query if mixed_density)
    - one close relative pair (REL_A x REL_B in pop1, 1st/2nd degree ~0.5 IBD1)
    When mixed_density=True, the first half of markers have normal MAF (~0.3) and are
    observed in all bundles, while the second half have low MAF (~0.04) and are ONLY
    observed in the 'dense' bundle (reproducing the Study 51 1240K x 2M denominator trap).
    """
    folder.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    m_total = 22 * markers_per_chr

    snp_lines = []
    p1 = np.empty(m_total, dtype=np.float64)
    p2 = np.empty(m_total, dtype=np.float64)
    is_1240k = np.zeros(m_total, dtype=bool)
    idx = 0
    for c in range(1, 23):
        for k in range(markers_per_chr):
            bp = 100_000 + k * 50_000
            # Keep outside chr6 MHC and chr8 inv
            if c == 6 and 25_000_000 <= bp <= 35_000_000:
                bp += 15_000_000
            if c == 8 and 7_000_000 <= bp <= 13_000_000:
                bp += 10_000_000
            morgans = (k + 1) * 0.008  # 0.8 cM spacing -> ~128 cM per chr
            a1, a2 = ("A", "C") if (k % 3 == 0) else ("C", "T")
            snp_lines.append(f"rs{c}_{k}\t{c}\t{morgans:.6f}\t{bp}\t{a1}\t{a2}\n")
            if mixed_density and k >= markers_per_chr // 2:
                # Dense-only ultra-rare sites depressing all-site mismatch rate
                p1[idx] = rng.uniform(0.01, 0.04)
                p2[idx] = rng.uniform(0.01, 0.04)
                is_1240k[idx] = False
            else:
                base = rng.uniform(0.20, 0.80)
                p1[idx] = np.clip(base + rng.normal(0, 0.14), 0.05, 0.95)
                p2[idx] = np.clip(base + rng.normal(0, 0.14), 0.05, 0.95)
                is_1240k[idx] = True
            idx += 1

    snp_p = folder / "markers.snp"
    snp_p.write_text("".join(snp_lines), encoding="utf-8")
    snp_sha = sha256(snp_p.read_bytes()).hexdigest()

    def sample_diploid(af: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        h0 = (rng.random(len(af)) < af).astype(np.uint8)
        h1 = (rng.random(len(af)) < af).astype(np.uint8)
        return h0, h1

    def pseudo_hap(h0: np.ndarray, h1: np.ndarray, mask: np.ndarray | None = None) -> np.ndarray:
        pick = rng.integers(0, 2, size=len(h0))
        alleles = np.where(pick == 0, h0, h1)
        codes = np.where(alleles == 1, 2, 0).astype(np.uint8)
        if mask is not None:
            codes[~mask] = 3
        return codes

    rows = []
    G_list = []

    # Build pop1 unrelated individuals
    pop1_haps = [sample_diploid(p1) for _ in range(n_pop1)]
    for i, (h0, h1) in enumerate(pop1_haps):
        gid = f"P1_{i:02d}"
        rows.append(dict(genetic_id=gid, master_id=gid, role="PRIMARY", source_bundle="dense", group="pop1"))
        G_list.append(pseudo_hap(h0, h1))

    # Build pop2 unrelated individuals
    for i in range(n_pop2):
        h0, h1 = sample_diploid(p2)
        gid = f"P2_{i:02d}"
        rows.append(dict(genetic_id=gid, master_id=gid, role="PRIMARY", source_bundle="dense", group="pop2"))
        G_list.append(pseudo_hap(h0, h1))

    # Add a true duplicate of P1_00 (independent pseudo-haploid draw from same diploid genome)
    dup_a = "P1_00"
    dup_b = "DUP_Q"
    h0_d, h1_d = pop1_haps[0]
    rows.append(dict(
        genetic_id=dup_b, master_id=dup_b, role="PRIMARY",
        source_bundle="query_1240k" if mixed_density else "dense", group="pop1",
    ))
    G_list.append(pseudo_hap(h0_d, h1_d, mask=is_1240k if mixed_density else None))

    # Add a second query profile (unrelated pop1) if mixed_density so query bundle has multiple samples
    if mixed_density:
        hq0, hq1 = sample_diploid(p1)
        rows.append(dict(genetic_id="Q_UNREL", master_id="Q_UNREL", role="PRIMARY",
                         source_bundle="query_1240k", group="pop1"))
        G_list.append(pseudo_hap(hq0, hq1, mask=is_1240k))

    # Add parent-child pair (REL_A = P1_01, REL_B inherits h0 of P1_01 + independent pop1 h1)
    rel_a = "P1_01"
    rel_b = "REL_CHILD"
    rh0, _ = pop1_haps[1]
    _, rh1_other = sample_diploid(p1)
    rows.append(dict(
        genetic_id=rel_b, master_id=rel_b, role="PRIMARY",
        source_bundle="query_1240k" if mixed_density else "dense", group="pop1",
    ))
    G_list.append(pseudo_hap(rh0, rh1_other, mask=is_1240k if mixed_density else None))

    G_mat = np.vstack(G_list)
    packed = _pack_dosages(G_mat)
    np.savez_compressed(
        folder / "panel.npz",
        genetic_id=np.asarray([r["genetic_id"] for r in rows], dtype=str),
        packed_mat=packed,
        snp_sha256=np.asarray(snp_sha),
    )
    with (folder / "panel.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["genetic_id", "master_id", "role", "source_bundle", "group"],
                           delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return folder, dup_a, dup_b, rel_a, rel_b


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


class PrescreenGlobalTests(unittest.TestCase):
    def test_decode_all_packed_bytes_and_seeded_heterozygotes(self):
        # Exercise the contiguous, small number of runs and fragmented paths.
        # The last byte is partial and the skipped profile contains only hets.
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            ids = np.array(list("ABCDE"))
            (root / "panel.tsv").write_text(
                "genetic_id\tmaster_id\trole\n" + "".join(
                    f"{g}\t{g}\t{'OTHER' if g == 'B' else 'PRIMARY'}\n" for g in ids
                ), encoding="utf-8")
            packed = np.tile(np.arange(256, dtype=np.uint8), (5, 1))
            packed[1] = 0x55
            packed[2] = packed[2, ::-1]
            packed[3:] = 0xFF
            packed[:, -1] = (packed[:, -1] & 0xC0) | 0x15
            for stride in (0, 251, 3):
                keep = [i for i in range(1021) if not stride or i % stride]
                (root / "markers.snp").write_text("".join(
                    f"s{i} {1 if not stride or i % stride else 23} 0 {i+1} A C\n"
                    for i in range(1021)), encoding="utf-8")
                np.savez(root / "panel.npz", genetic_id=ids, packed_mat=packed,
                         snp_sha256=pg.file_sha256(root / "markers.snp"))
                for policy in ("pseudo-haploid", "missing"):
                    rng = np.random.default_rng(77)
                    expected = []
                    for src in packed[[0, 2, 3, 4]]:
                        raw = np.array([(int(src[i // 4]) >> (6 - 2 * (i % 4))) & 3 for i in keep])
                        row = np.array([0, 2, 1, 2], dtype=np.uint8)[raw]
                        if policy == "pseudo-haploid" and (raw == 1).any():
                            row[raw == 1] = rng.integers(0, 2, size=int((raw == 1).sum()), dtype=np.uint8)
                        expected.append(row)
                    rows, smap, calls, _, n_het = pg.load_packed_bundle(root, het_policy=policy, seed=77)
                    self.assertEqual([r["genetic_id"] for r in rows], list("ACDE"))
                    self.assertEqual(n_het, 2)
                    np.testing.assert_array_equal(smap.idx, keep)
                    np.testing.assert_array_equal(calls, expected)
            # Reject mode must ignore heterozygotes in padding, excluded
            # markers and non-primary profiles, even on the fragmented map.
            raw = np.ones((5, 1024), dtype=np.uint8)
            raw[np.ix_([0, 2, 3, 4], keep)] = 2
            np.savez(root / "panel.npz", genetic_id=ids, packed_mat=_pack_dosages(raw),
                     snp_sha256=pg.file_sha256(root / "markers.snp"))
            _, _, calls, _, n_het = pg.load_packed_bundle(root, het_policy="reject")
            self.assertEqual(n_het, 0)
            self.assertTrue((calls == 1).all())
            with self.assertRaisesRegex(ValueError, "Heterozygous"):
                pg.load_packed_bundle(root, het_policy="reject", primary_only=False)

    def test_gpu_tile_limits(self):
        for q, n, m in [(13706, 13706, 16384), (1, 80000, 16), (8777, 52, 137)]:
            for budget in (1 << 20, 512 << 20, 2 << 30):
                edge = prescreen_gpu._tile_edge(q, n, m, budget)
                self.assertTrue(0 < edge <= 65535)
                size, offsets = prescreen_gpu._layout(min(edge, q), min(edge, n), m)
                self.assertLessEqual(size, budget)
                self.assertTrue(all(offset % 256 == 0 for offset in offsets))
        self.assertLess(prescreen_gpu._tile_edge(13706, 13706, 16384, 512 << 20), 13706)
        self.assertEqual(prescreen_gpu._tile_edge(13706, 13706, 16384, 2 << 30), 13706)
        with self.assertRaisesRegex(RuntimeError, "Insufficient"):
            prescreen_gpu._tile_edge(1, 1, 1, 0)

    def test_audit_counts_and_query_geometry(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            bundle, *_ = _write_synthetic_bundle(root / "bundle", mixed_density=True)
            common = ["--bundle", str(bundle), "--query-bundle", "query_1240k", "--identity-only"]
            with patch("ctypes.CDLL", side_effect=OSError("no HIP runtime")):
                with self.assertRaisesRegex(RuntimeError, "ROCM_PATH.*--count-backend numpy"):
                    pg.main(common + ["--count-backend", "rocm", "--out", str(root / "missing")])
                with self.assertRaisesRegex(RuntimeError, "NVIDIA driver.*--count-backend numpy"):
                    pg.main(common + ["--count-backend", "cuda", "--out", str(root / "missing")])
                for mode, size in (("rocm", "0"), ("cuda", "-1"), ("numpy", "1")):
                    with self.assertRaisesRegex(ValueError, "gpu-memory-mib"):
                        pg.main(common + ["--count-backend", mode, "--gpu-memory-mib", size,
                                          "--out", str(root / "missing")])
                self.assertFalse((root / "missing").exists())
                pg.main(common + ["--out", str(root / "default")])
                pg.main(common + ["--audit-counts", "--out", str(root / "audit")])
            self.assertFalse((root / "default" / "count_audit.tsv").exists())
            for f in ("identity_centers.tsv", "identity_audit.tsv"):
                self.assertEqual((root / "default" / f).read_bytes(), (root / "audit" / f).read_bytes())
            records = _read_tsv(root / "audit" / "count_audit.tsv")
            self.assertEqual([int(r["block"]) for r in records], list(range(1, 23)))
            self.assertEqual({(r["left"], r["right"], r["markers"]) for r in records}, {("3", "39", "80")})
            rows, _, g, *_ = pg.load_packed_bundle(bundle)
            q = [i for i, row in enumerate(rows) if row["source_bundle"] == "query_1240k"]
            ov, d = pg._accumulate_gemm_block(g[q, :80], g[:, :80])
            self.assertEqual(records[0]["sha256"], sha256(ov.tobytes() + d.tobytes()).hexdigest())

    def test_recovers_duplicate_hold_and_relative_in_structured_panel(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            bundle, dup_a, dup_b, rel_a, rel_b = _write_synthetic_bundle(root / "bundle", mixed_density=False)
            out = root / "out"
            rc = pg.main([
                "--bundle", str(bundle),
                "--out", str(out),
                "--rank", "3",
                "--min-ov-all", "1500",
                "--min-ov-tv", "400",
                "--min-z", "4.0",
                "--min-z-tv", "2.0",
                "--max-ratio", "0.95",
                "--group-col", "group",
            ])
            self.assertEqual(rc, 0)

            dups = _read_tsv(out / "identity_audit.tsv")
            dup_pairs = {(r["a"], r["b"]): r for r in dups}
            expected_dup = tuple(sorted((dup_a, dup_b)))
            self.assertIn(expected_dup, dup_pairs)
            self.assertEqual(dup_pairs[expected_dup]["status"], "hold")
            self.assertLess(float(dup_pairs[expected_dup]["median_ratio"]), 0.56)
            # Parent-child (ratio ~0.75) must NOT be flagged as duplicate hold
            expected_rel = tuple(sorted((rel_a, rel_b)))
            self.assertNotIn(expected_rel, dup_pairs)

            leads = _read_tsv(out / "prescreen_leads.tsv")
            lead_pairs = {(r["a"], r["b"]): r for r in leads}
            self.assertIn(expected_rel, lead_pairs)
            self.assertEqual(lead_pairs[expected_rel]["identity_hold"], "0")
            self.assertIn(expected_dup, lead_pairs)
            self.assertEqual(lead_pairs[expected_dup]["identity_hold"], "1")
            # Unrelated pop1 x pop1 or pop2 x pop2 pairs should not flood leads
            self.assertLessEqual(len(leads), 4)

            # Verify saved embedding.npz
            with np.load(out / "embedding.npz", allow_pickle=False) as z:
                self.assertEqual(z["embedding"].shape[0], 38)
                self.assertIn("r_all", z)

    def test_mixed_density_uniform_mask_prevents_duplicate_miss(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            bundle, dup_a, dup_b, rel_a, rel_b = _write_synthetic_bundle(
                root / "bundle", markers_per_chr=220, mixed_density=True,
            )
            expected_dup = tuple(sorted((dup_a, dup_b)))

            # Without uniform masking (all-sites centering on dense+rare), true duplicate median inflates > 0.65!
            out_naive = root / "out_naive"
            pg.main([
                "--bundle", str(bundle),
                "--out", str(out_naive),
                "--identity-only",
                "--dup-min-chr-ov", "20",
            ])
            naive_centers = [float(r["median"]) for r in _read_tsv(out_naive / "identity_centers.tsv")]
            naive_dups = {(r["a"], r["b"]): r for r in _read_tsv(out_naive / "identity_audit.tsv")}

            # With --query-bundle query_1240k (uniform 1240K overlap centering + uniform SVD), duplicate recovers near ~0.50!
            out_unif = root / "out_unif"
            pg.main([
                "--bundle", str(bundle),
                "--out", str(out_unif),
                "--query-bundle", "query_1240k",
                "--rank", "2",
                "--min-ov-all", "1500",
                "--min-ov-tv", "500",
                "--min-z", "4.0",
                "--min-z-tv", "2.0",
                "--dup-min-chr-ov", "20",
            ])
            unif_centers = [float(r["median"]) for r in _read_tsv(out_unif / "identity_centers.tsv")]
            unif_dups = {(r["a"], r["b"]): r for r in _read_tsv(out_unif / "identity_audit.tsv")}
            unif_leads = {(r["a"], r["b"]): r for r in _read_tsv(out_unif / "prescreen_leads.tsv")}

            # Uniform centers are higher than dense-rare-diluted naive centers
            self.assertGreater(float(np.median(unif_centers)), float(np.median(naive_centers)) + 0.05)
            # Naive misses the hold because rare dense sites dragged the baseline down
            self.assertNotIn(expected_dup, naive_dups)
            # Uniform-masked query sweep cleanly recovers the exact hold near 0.50 and the relative!
            self.assertIn(expected_dup, unif_dups)
            self.assertEqual(unif_dups[expected_dup]["status"], "hold")
            self.assertLess(float(unif_dups[expected_dup]["median_ratio"]), 0.58)
            self.assertLess(float(unif_leads[expected_dup]["r_all"]), 0.56)
            self.assertIn(tuple(sorted((rel_a, rel_b))), unif_leads)

    def test_het_reject_policy_and_nonempty_out_guard(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            bundle, *_ = _write_synthetic_bundle(root / "bundle", mixed_density=False)
            # Inject a heterozygous call (code 1) into panel.npz
            with np.load(bundle / "panel.npz", allow_pickle=False) as z:
                pmat = z["packed_mat"].copy()
                pmat[0, 0] = (pmat[0, 0] & 0x3F) | (1 << 6)
                np.savez_compressed(
                    bundle / "panel.npz",
                    genetic_id=z["genetic_id"], packed_mat=pmat, snp_sha256=z["snp_sha256"],
                )
            with self.assertRaises(ValueError):
                pg.main(["--bundle", str(bundle), "--out", str(root / "o1"), "--het-policy", "reject"])

            # Non-empty output directory fails closed
            nonempty = root / "exists"
            nonempty.mkdir()
            (nonempty / "keep.txt").write_text("x", encoding="utf-8")
            with self.assertRaises(ValueError):
                pg.main(["--bundle", str(bundle), "--out", str(nonempty)])

    def test_reference_basis_projection_resists_mega_pedigree_absorption(self):
        """Fitting OOF-SVD on an isolated reference basis keeps mega-pedigree relatives and
        bipartite orphan attachments from being absorbed into low-rank SVD axes."""
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            rng = np.random.default_rng(2026)
            m_chr = 180
            m_total = 22 * m_chr
            snp_lines = []
            base = rng.uniform(0.20, 0.80, size=m_total)
            pops = [np.clip(base + rng.normal(0, 0.14, size=m_total), 0.05, 0.95) for _ in range(3)]
            idx = 0
            for c in range(1, 23):
                for k in range(m_chr):
                    bp = 100_000 + k * 50_000
                    if c == 6 and 25_000_000 <= bp <= 35_000_000:
                        bp += 15_000_000
                    if c == 8 and 7_000_000 <= bp <= 13_000_000:
                        bp += 10_000_000
                    a1, a2 = ("A", "C") if (k % 3 == 0) else ("C", "T")
                    snp_lines.append(f"rs{c}_{k}\t{c}\t{(k + 1) * 0.008:.6f}\t{bp}\t{a1}\t{a2}\n")
                    idx += 1

            bundle = root / "bundle"
            bundle.mkdir()
            snp_p = bundle / "markers.snp"
            snp_p.write_text("".join(snp_lines), encoding="utf-8")
            snp_sha = sha256(snp_p.read_bytes()).hexdigest()

            def sample_dip(af):
                return (rng.random(m_total) < af).astype(np.uint8), (rng.random(m_total) < af).astype(np.uint8)

            def phap(h0, h1):
                alleles = np.where(rng.integers(0, 2, size=m_total) == 0, h0, h1)
                return np.where(alleles == 1, 2, 0).astype(np.uint8)

            def make_child(pA, pB):
                c0 = np.empty(m_total, dtype=np.uint8)
                c1 = np.empty(m_total, dtype=np.uint8)
                for c in range(22):
                    lo, hi = c * m_chr, (c + 1) * m_chr
                    xo0, s0 = int(rng.integers(lo, hi)), int(rng.integers(0, 2))
                    c0[lo:xo0], c0[xo0:hi] = pA[s0][lo:xo0], pA[1 - s0][xo0:hi]
                    xo1, s1 = int(rng.integers(lo, hi)), int(rng.integers(0, 2))
                    c1[lo:xo1], c1[xo1:hi] = pB[s1][lo:xo1], pB[1 - s1][xo1:hi]
                return c0, c1

            # 30 isolated unrelated per pop (90 total), plus a 24-person pop0 mega-pedigree in 'connected'
            fA, fB = sample_dip(pops[0]), sample_dip(pops[0])
            kids = [make_child(fA, fB) for _ in range(8)]
            gkids = [make_child(kids[i % 8], sample_dip(pops[0])) for i in range(14)]
            # One isolated individual (ISO_0_00) is a 2nd-deg grandchild of fA
            orphan_grandkid = make_child(make_child(fA, sample_dip(pops[0])), sample_dip(pops[0]))
            # One unrelated pop2 person also placed in 'connected' to check spectral coordinate alignment
            conn_pop2_unrel = sample_dip(pops[2])

            rows = []
            G_list = []
            for p in range(3):
                for j in range(30):
                    dip = orphan_grandkid if (p == 0 and j == 0) else sample_dip(pops[p])
                    gid = f"ISO_{p}_{j:02d}"
                    rows.append(dict(genetic_id=gid, master_id=gid, role="PRIMARY", cohort_role="isolated", pop=f"pop{p}"))
                    G_list.append(phap(*dip))

            conn_dips = [fA, fB] + kids + gkids
            for j, dip in enumerate(conn_dips):
                gid = f"FAM_{j:02d}"
                rows.append(dict(genetic_id=gid, master_id=gid, role="PRIMARY", cohort_role="connected", pop="pop0"))
                G_list.append(phap(*dip))
            rows.append(dict(genetic_id="CONN_P2", master_id="CONN_P2", role="PRIMARY", cohort_role="connected", pop="pop2"))
            G_list.append(phap(*conn_pop2_unrel))

            packed = _pack_dosages(np.vstack(G_list))
            np.savez_compressed(
                bundle / "panel.npz",
                genetic_id=np.asarray([r["genetic_id"] for r in rows], dtype=str),
                packed_mat=packed,
                snp_sha256=np.asarray(snp_sha),
            )
            with (bundle / "panel.tsv").open("w", encoding="utf-8", newline="") as f:
                w = csv.DictWriter(
                    f, fieldnames=["genetic_id", "master_id", "role", "cohort_role", "pop"],
                    delimiter="\t", lineterminator="\n",
                )
                w.writeheader()
                w.writerows(rows)

            # 1. Naive full-matrix SVD at rank=8 lets the 24-person pedigree absorb itself
            out_full = root / "full"
            pg.main([
                "--bundle", str(bundle), "--out", str(out_full),
                "--rank", "8", "--min-ov-all", "2000", "--min-ov-tv", "500",
                "--all-pairs",
            ])
            full_map = {(r["a"], r["b"]): r for r in _read_tsv(out_full / "prescreen_leads.tsv")}

            # 2. Reference-basis SVD on cohort_role=isolated projects 'connected' cleanly out-of-sample
            out_ref = root / "ref"
            pg.main([
                "--bundle", str(bundle), "--out", str(out_ref),
                "--basis-col", "cohort_role=isolated",
                "--group-col", "cohort_role",
                "--rank", "8", "--min-ov-all", "2000", "--min-ov-tv", "500",
                "--all-pairs",
            ])
            ref_map = {(r["a"], r["b"]): r for r in _read_tsv(out_ref / "prescreen_leads.tsv")}
            ref_manifest = {r["key"]: r["value"] for r in _read_tsv(out_ref / "prescreen_manifest.tsv")}
            self.assertEqual(ref_manifest["basis_mode"], "reference_projection")
            self.assertEqual(ref_manifest["basis_profiles"], "90")

            # Inside connected pedigree (parent-child FAM_00 x FAM_02): full absorbs it (>0.92), ref keeps ~0.75
            pc_key = ("FAM_00", "FAM_02")
            self.assertGreater(float(full_map[pc_key]["r_all"]), 0.92)
            self.assertLess(float(ref_map[pc_key]["r_all"]), 0.80)
            self.assertGreater(float(ref_map[pc_key]["z_all"]), float(full_map[pc_key]["z_all"]) + 5.0)

            # Bipartite orphan attachment (FAM_00 x ISO_0_00): ref recovers cleaner ratio and higher Z
            bip_key = ("FAM_00", "ISO_0_00")
            self.assertLess(float(ref_map[bip_key]["r_all"]), float(full_map[bip_key]["r_all"]) - 0.02)
            self.assertGreater(float(ref_map[bip_key]["z_all"]), float(full_map[bip_key]["z_all"]) + 1.5)

            # Projected embedding places CONN_P2 closest to pop2 isolated peers (not pop0/pop1)
            with np.load(out_ref / "embedding.npz", allow_pickle=False) as z:
                self.assertEqual(int(z["basis_profiles"]), 90)
                emb = z["embedding"]
                gids = list(z["genetic_id"])
                ci = gids.index("CONN_P2")
                iso_idx = [i for i, g in enumerate(gids) if g.startswith("ISO_")]
                dists = np.linalg.norm(emb[iso_idx] - emb[ci], axis=1)
                nearest5 = [gids[iso_idx[k]] for k in np.argsort(dists)[:5]]
                self.assertTrue(all(g.startswith("ISO_2_") for g in nearest5), nearest5)

            # 3. --basis-ids accepts a TSV (like select_cohort.py cohort_members.tsv) and matches --basis-col exactly
            basis_tsv = root / "basis_members.tsv"
            with basis_tsv.open("w", encoding="utf-8", newline="") as f:
                w = csv.DictWriter(f, fieldnames=["genetic_id", "cohort_role"], delimiter="\t", lineterminator="\n")
                w.writeheader()
                for r in rows:
                    if r["cohort_role"] == "isolated":
                        w.writerow(dict(genetic_id=r["genetic_id"], cohort_role=r["cohort_role"]))
            out_ids = root / "ref_ids"
            pg.main([
                "--bundle", str(bundle), "--out", str(out_ids),
                "--basis-ids", str(basis_tsv),
                "--group-col", "cohort_role", "--cross-group-only",
                "--rank", "8", "--min-ov-all", "2000", "--min-ov-tv", "500",
                "--min-z", "4.0", "--min-z-tv", "2.0", "--max-ratio", "0.95",
            ])
            bipartite_leads = {(r["a"], r["b"]): r for r in _read_tsv(out_ids / "prescreen_leads.tsv")}
            self.assertIn(bip_key, bipartite_leads)
            self.assertTrue(all(r["group_a"] != r["group_b"] for r in bipartite_leads.values()))
            self.assertEqual(bipartite_leads[bip_key]["r_all"], ref_map[bip_key]["r_all"])

            # 4. Repeated --basis-col (OR within column, AND across columns) works cleanly
            out_multi = root / "ref_multi"
            pg.main([
                "--bundle", str(bundle), "--out", str(out_multi),
                "--basis-col", "pop=pop0", "--basis-col", "pop=pop1",
                "--basis-col", "cohort_role=isolated",
                "--rank", "6", "--min-ov-all", "2000", "--min-ov-tv", "500",
            ])
            multi_manifest = {r["key"]: r["value"] for r in _read_tsv(out_multi / "prescreen_manifest.tsv")}
            self.assertEqual(multi_manifest["basis_mode"], "reference_projection")
            self.assertEqual(multi_manifest["basis_profiles"], "60")

            # Fail-closed validation checks
            with self.assertRaises(ValueError):
                pg.main([
                    "--bundle", str(bundle), "--out", str(root / "bad1"),
                    "--basis-col", "cohort_role=isolated", "--basis-ids", str(basis_tsv),
                ])
            with self.assertRaises(ValueError):
                pg.main([
                    "--bundle", str(bundle), "--out", str(root / "bad2"),
                    "--basis-col", "cohort_role=isolated", "--identity-only",
                ])
            with self.assertRaises(ValueError):
                pg.main([
                    "--bundle", str(bundle), "--out", str(root / "bad3"),
                    "--basis-col", "missing_col=isolated",
                ])


class GpuChecks:
    def test_counts_against_numpy(self):
        rng = np.random.default_rng(5)
        with self.counter_class(memory_mib=1) as counter:
            for rows, markers, chunk in (
                (1, 1, 1), (63, 31, 32), (64, 32, 32), (65, 33, 32),
                (129, 511, 70), (131, 16389, 16384), (537, 1871, 1137), (3, 76, 13),
            ):
                g = rng.integers(0, 3, size=(rows, markers), dtype=np.uint8)
                g[0] = 2
                for a, b in ((g, g.view()), (g[:11], g), (g[::-1], g), (g[:, ::2], g[:, ::2]),
                             (g, g[:11]), (g[::2], g[::-1])):
                    reference = pg._accumulate_gemm_block(a, b, chunk=chunk)
                    actual = counter(a, b, chunk=chunk)
                    self.assertLessEqual(counter.workspace_bytes, 1024**2)
                    for expected, observed in zip(reference, actual):
                        self.assertEqual(observed.dtype, np.float32)
                        self.assertEqual(observed.shape, expected.shape)
                        self.assertEqual(observed.tobytes(), expected.tobytes())
            with self.assertRaises(ValueError):
                counter(g, g[:, :-1])
            with self.assertRaises(ValueError):
                counter(g, g, chunk=0)
            tall = np.broadcast_to(np.uint8(0), (65536, 1))
            for a, b in ((tall, tall[:1]), (tall[:1], tall)):
                ov, d = counter(a, b)
                self.assertTrue((ov == 1).all() and (d == 0).all())
            for shape in ((0, 1), (1, 2**24 + 1)):
                oversized = np.broadcast_to(np.uint8(0), shape)
                with self.assertRaisesRegex(ValueError, "dimensions"):
                    counter(oversized, oversized)
        self.assertEqual(counter.workspace_bytes, 0)

    def test_complete_screens_against_numpy(self):
        def hashes(folder):
            return [r["sha256"] for r in _read_tsv(folder / "count_audit.tsv")]

        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            bundle, *_ = _write_synthetic_bundle(root / "bundle", mixed_density=True)
            for i, opts in enumerate((
                ["--query-bundle", "query_1240k"],
                ["--uniform-bundle-mask", "--basis-col", "source_bundle=dense"],
                ["--query-bundle", "query_1240k", "--no-uniform-svd"],
            )):
                cpu, gpu = root / f"cpu{i}", root / f"gpu{i}"
                for mode, path in (("numpy", cpu), (self.backend, gpu)):
                    limit = ["--gpu-memory-mib", "1"] if path == gpu and i else []
                    pg.main(["--bundle", str(bundle), "--out", str(path), "--count-backend", mode,
                             "--audit-counts", "--all-pairs", "--rank", "2",
                             "--min-ov-all", "1500", "--min-ov-tv", "400", *limit, *opts])
                manifest = {r["key"]: r["value"] for r in _read_tsv(gpu / "prescreen_manifest.tsv")}
                self.assertEqual(manifest["count_backend"], self.backend)
                budget = int(manifest["gpu_budget_bytes"])
                self.assertLessEqual(budget, (1 if i else 2048) * 1024**2)
                self.assertTrue(0 < int(manifest["gpu_workspace_bytes"]) <= budget)
                for f in ("identity_centers.tsv", "identity_audit.tsv", "calibration.tsv",
                          "prescreen_leads.tsv", "embedding.npz"):
                    self.assertEqual((cpu / f).read_bytes(), (gpu / f).read_bytes(), f)
                self.assertEqual(len(hashes(cpu)), 66)
                self.assertEqual(hashes(cpu), hashes(gpu))


@unittest.skipUnless(os.environ.get("PRESCREEN_TEST_ROCM") == "1", "set PRESCREEN_TEST_ROCM=1 on AMD GPU")
class RocmTests(GpuChecks, unittest.TestCase):
    backend = "rocm"
    counter_class = prescreen_rocm.RocmCounter


@unittest.skipUnless(os.environ.get("PRESCREEN_TEST_CUDA") == "1", "set PRESCREEN_TEST_CUDA=1 on NVIDIA GPU")
class CudaTests(GpuChecks, unittest.TestCase):
    backend = "cuda"
    counter_class = prescreen_cuda.CudaCounter


if __name__ == "__main__":
    unittest.main()

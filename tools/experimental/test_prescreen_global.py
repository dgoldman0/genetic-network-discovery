"""Unit tests for tools/experimental/prescreen_global.py."""
from __future__ import annotations

import csv
from hashlib import sha256
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

TOOLS_DIR = Path(__file__).resolve().parent
if str(TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(TOOLS_DIR))

import prescreen_global as pg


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


if __name__ == "__main__":
    unittest.main()

"""Tests for tools/experimental/pack_panel.py."""
from __future__ import annotations

from hashlib import sha256
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools" / "experimental"))
sys.path.insert(0, str(ROOT))

import pack_panel
from adaptive_kinship import panels as ak_panels


def write_plink_fixture(
    prefix: Path,
    g_n_by_m: np.ndarray,
    ids: list[str],
    markers: list[tuple[str, int, float, int, str, str]],
) -> None:
    """Write a PLINK 1.9 SNP-major .bed/.bim/.fam fixture from (N, M) dosages in {0,1,2,3}."""
    n, m = g_n_by_m.shape
    with Path(str(prefix) + ".fam").open("w", encoding="utf-8") as f:
        for i, gid in enumerate(ids):
            f.write(f"FAM{i // 4} {gid} 0 0 {(i % 2) + 1} -9\n")
    with Path(str(prefix) + ".bim").open("w", encoding="utf-8") as f:
        for sid, c, gpos, bp, a1, a2 in markers:
            f.write(f"{c}\t{sid}\t{gpos:.6f}\t{bp}\t{a1}\t{a2}\n")
    # AK dosage (copies of A1) -> PLINK 2-bit: 2->00(0), 3->01(1), 1->10(2), 0->11(3)
    ak_to_plink = np.array([3, 2, 0, 1], dtype=np.uint8)
    row_bytes = (n + 3) // 4
    pad = row_bytes * 4 - n
    with Path(str(prefix) + ".bed").open("wb") as f:
        f.write(b"\x6c\x1b\x01")
        for j in range(m):
            codes = ak_to_plink[g_n_by_m[:, j]]
            if pad:
                codes = np.concatenate([codes, np.zeros(pad, dtype=np.uint8)])
            packed = np.bitwise_or.reduce(
                codes.reshape(-1, 4) << np.array([0, 2, 4, 6], dtype=np.uint8), axis=1
            )
            f.write(packed.tobytes())


def write_eigenstrat_fixture(
    prefix: Path,
    g_n_by_m: np.ndarray,
    ids: list[str],
    markers: list[tuple[str, int, float, int, str, str]],
    mode: str,
) -> None:
    """Write text EIGENSTRAT, PACKEDANCESTRYMAP GENO, or TGENO fixture."""
    n, m = g_n_by_m.shape
    with Path(str(prefix) + ".ind").open("w", encoding="utf-8") as f:
        for i, gid in enumerate(ids):
            f.write(f"{gid} {'M' if i % 2 == 0 else 'F'} POP0\n")
    with Path(str(prefix) + ".snp").open("w", encoding="utf-8") as f:
        for sid, c, gpos, bp, a1, a2 in markers:
            f.write(f"{sid} {c} {gpos:.6f} {bp} {a1} {a2}\n")
    geno = Path(str(prefix) + ".geno")
    if mode == "text":
        chars = np.array(list("0129"))
        with geno.open("w", encoding="utf-8") as f:
            for j in range(m):
                f.write("".join(chars[g_n_by_m[:, j]]) + "\n")
    elif mode == "packedancestrymap":
        rlen = max(48, (n + 3) // 4)
        pad = rlen * 4 - n
        hdr = f"GENO {n} {m} 0 0".encode("ascii")
        hdr = hdr + b"\0" * (rlen - len(hdr))
        with geno.open("wb") as f:
            f.write(hdr)
            for j in range(m):
                row = g_n_by_m[:, j]
                if pad:
                    row = np.concatenate([row, np.full(pad, 3, dtype=np.uint8)])
                packed = np.bitwise_or.reduce(
                    row.reshape(-1, 4) << np.array([6, 4, 2, 0], dtype=np.uint8), axis=1
                )
                f.write(packed.tobytes())
    elif mode == "tgeno":
        row_bytes = (m + 3) // 4
        pad = row_bytes * 4 - m
        hdr = f"TGENO {n} {m} 0 0".encode("ascii")
        hdr = hdr + b"\0" * (48 - len(hdr))
        with geno.open("wb") as f:
            f.write(hdr)
            for i in range(n):
                row = g_n_by_m[i]
                if pad:
                    row = np.concatenate([row, np.full(pad, 3, dtype=np.uint8)])
                packed = np.bitwise_or.reduce(
                    row.reshape(-1, 4) << np.array([6, 4, 2, 0], dtype=np.uint8), axis=1
                )
                f.write(packed.tobytes())
    else:
        raise ValueError(mode)


def decode_npz(npz_path: Path, n_snps: int) -> tuple[list[str], np.ndarray]:
    with np.load(npz_path, allow_pickle=False) as z:
        ids = list(z["genetic_id"])
        packed = z["packed_mat"]
    lut = ((np.arange(256)[:, None] >> np.array([6, 4, 2, 0])) & 3).astype(np.uint8)
    g = lut[packed].reshape(len(ids), -1)[:, :n_snps]
    return ids, g


class TestPackPanel(unittest.TestCase):
    def _synthetic_autosomal_data(self, n: int = 17, per_chr: int = 19, *, with_hets: bool = False):
        """Non-multiple-of-4 sample and SNP counts across all 22 autosomes."""
        rng = np.random.default_rng(12345)
        m = 22 * per_chr
        ids = [f"IND{i:02d}" for i in range(n)]
        markers = []
        for c in range(1, 23):
            for j in range(per_chr):
                a2 = "G" if j % 2 == 0 else "C"
                markers.append((f"rs_{c}_{j}", c, 0.01 * (j + 1), 100000 + 50000 * j, "A", a2))
        probs = [0.45, 0.0, 0.45, 0.10] if not with_hets else [0.35, 0.20, 0.35, 0.10]
        g = rng.choice(np.array([0, 1, 2, 3], dtype=np.uint8), size=(n, m), p=probs)
        return ids, markers, g

    def test_plink_and_all_eigenstrat_formats_match_bit_for_bit_and_load_in_adaptive_kinship(self):
        ids, markers, g = self._synthetic_autosomal_data(n=17, per_chr=19, with_hets=False)
        with TemporaryDirectory() as td:
            root = Path(td)
            write_plink_fixture(root / "src_plink", g, ids, markers)
            write_eigenstrat_fixture(root / "src_text", g, ids, markers, "text")
            write_eigenstrat_fixture(root / "src_pam", g, ids, markers, "packedancestrymap")
            write_eigenstrat_fixture(root / "src_tgeno", g, ids, markers, "tgeno")

            outputs = {}
            for name, flag, prefix in (
                ("plink", "--plink", root / "src_plink"),
                ("text", "--eigenstrat", root / "src_text"),
                ("pam", "--eigenstrat", root / "src_pam"),
                ("tgeno", "--eigenstrat", root / "src_tgeno"),
            ):
                out_dir = root / f"out_{name}"
                rc = pack_panel.main([flag, str(prefix), "--out", str(out_dir)])
                self.assertEqual(rc, 0)
                out_ids, out_g = decode_npz(out_dir / "panel.npz", len(markers))
                self.assertEqual(out_ids, ids)
                np.testing.assert_array_equal(out_g, g)
                # Load directly into Adaptive Kinship and compute 3-fold moments!
                panel = ak_panels.load_panel(out_dir / "panel.tsv", out_dir / "panel.npz", out_dir / "markers.snp")
                self.assertEqual(len(panel.rows), len(ids))
                moms = ak_panels.moments(panel)
                self.assertEqual(moms.shape, (3, 2, 3, len(ids), len(ids)))
                outputs[name] = (out_dir / "panel.npz").read_bytes()

            # All four format conversions produce byte-identical genotype decoding
            for name in ("text", "pam", "tgeno"):
                _, g_other = decode_npz(root / f"out_{name}" / "panel.npz", len(markers))
                np.testing.assert_array_equal(g_other, g)

    def test_target_snp_harmonization_polarity_strand_and_ambiguous_exclusion(self):
        ids = [f"P{i}" for i in range(5)]
        # Target map: 6 sites (direct, polarity flip, strand flip, strand+polarity, ambiguous A/T, target-only)
        target_markers = [
            ("t0", 1, 0.01, 1000, "A", "G"),  # direct
            ("t1", 1, 0.02, 2000, "C", "A"),  # polarity flip in source (A/C)
            ("t2", 1, 0.03, 3000, "A", "C"),  # strand flip in source (T/G)
            ("t3", 1, 0.04, 4000, "A", "C"),  # strand + polarity in source (G/T)
            ("t4", 1, 0.05, 5000, "A", "T"),  # ambiguous A/T -> dropped under --allow-strand-flip
            ("t5", 1, 0.06, 6000, "G", "T"),  # absent in source -> filled missing (3)
        ]
        src_markers = [
            ("s0", 1, 1.0, 1000, "A", "G"),   # direct (cM units!)
            ("s1", 1, 2.0, 2000, "A", "C"),   # polarity flip -> flips 0 <-> 2
            ("s2", 1, 3.0, 3000, "T", "G"),   # complement match
            ("s3", 1, 4.0, 4000, "G", "T"),   # complement + polarity flip -> flips 0 <-> 2
            ("s4", 1, 5.0, 5000, "T", "A"),   # reversed A/T -> polarity match when no strand flip, dropped if strand-flip
            ("s_dup1", 1, 7.0, 7000, "A", "G"),
            ("s_dup2", 1, 7.0, 7000, "A", "G"),  # duplicate bp -> dropped
        ]
        # Dosages in source (copies of source A1):
        g_src = np.array([
            [2, 2, 2, 2, 2, 0, 0],
            [0, 0, 0, 0, 0, 2, 2],
            [3, 3, 3, 3, 3, 3, 3],
            [2, 0, 2, 0, 2, 0, 0],
            [0, 2, 0, 2, 0, 2, 2],
        ], dtype=np.uint8)
        with TemporaryDirectory() as td:
            root = Path(td)
            t_path = root / "target.snp"
            with t_path.open("w", encoding="utf-8") as f:
                for sid, c, m_pos, bp, ref, alt in target_markers:
                    f.write(f"{sid} {c} {m_pos:.6f} {bp} {ref} {alt}\n")
            write_plink_fixture(root / "src", g_src, ids, src_markers)

            # Without --allow-strand-flip: matches t0 (direct), t1 (flip), t4 (exact polarity flip T/A vs A/T); skips t2, t3, t5
            out_strict = root / "out_strict"
            pack_panel.main(["--plink", str(root / "src"), "--target-snp", str(t_path), "--out", str(out_strict)])
            self.assertEqual((out_strict / "markers.snp").read_bytes(), t_path.read_bytes())
            _, gs = decode_npz(out_strict / "panel.npz", len(target_markers))
            np.testing.assert_array_equal(gs[:, 0], [2, 0, 3, 2, 0])  # direct
            np.testing.assert_array_equal(gs[:, 1], [0, 2, 3, 2, 0])  # flipped
            np.testing.assert_array_equal(gs[:, 2], [3, 3, 3, 3, 3])  # strand not enabled
            np.testing.assert_array_equal(gs[:, 3], [3, 3, 3, 3, 3])  # strand not enabled
            np.testing.assert_array_equal(gs[:, 4], [0, 2, 3, 0, 2])  # same-strand polarity flip on A/T
            np.testing.assert_array_equal(gs[:, 5], [3, 3, 3, 3, 3])  # missing on source

            # With --allow-strand-flip: also recovers t2/t3, and drops ambiguous A/T site t4 to missing
            out_sf = root / "out_sf"
            pack_panel.main([
                "--plink", str(root / "src"), "--target-snp", str(t_path),
                "--allow-strand-flip", "--out", str(out_sf),
            ])
            _, gsf = decode_npz(out_sf / "panel.npz", len(target_markers))
            np.testing.assert_array_equal(gsf[:, 2], [2, 0, 3, 2, 0])  # complement direct
            np.testing.assert_array_equal(gsf[:, 3], [0, 2, 3, 2, 0])  # complement + polarity flip
            np.testing.assert_array_equal(gsf[:, 4], [3, 3, 3, 3, 3])  # ambiguous A/T dropped
            np.testing.assert_array_equal(gsf[:, 5], [3, 3, 3, 3, 3])

    def test_het_policies_and_bim_units_and_roster_overlay(self):
        ids, markers, g = self._synthetic_autosomal_data(n=14, per_chr=6, with_hets=True)
        with TemporaryDirectory() as td:
            root = Path(td)
            # Zero genetic map in .bim -> must fail without --target-snp
            zero_markers = [(sid, c, 0.0, bp, a1, a2) for sid, c, _, bp, a1, a2 in markers]
            write_plink_fixture(root / "zero_map", g, ids, zero_markers)
            with self.assertRaisesRegex(ValueError, "all zero"):
                pack_panel.main(["--plink", str(root / "zero_map"), "--het-policy", "keep", "--out", str(root / "o0")])

            # cM-scaled .bim (100x Morgans) auto-converts to Morgans
            cm_markers = [(sid, c, m_pos * 100.0 + 11.0, bp, a1, a2) for sid, c, m_pos, bp, a1, a2 in markers]
            write_plink_fixture(root / "cm_src", g, ids, cm_markers)

            # Default --het-policy reject blocks heterozygous calls
            with self.assertRaisesRegex(ValueError, "heterozygous"):
                pack_panel.main(["--plink", str(root / "cm_src"), "--out", str(root / "o_rej")])

            # --het-policy missing masks dosage=1 to 3
            out_miss = root / "o_miss"
            pack_panel.main(["--plink", str(root / "cm_src"), "--het-policy", "missing", "--out", str(out_miss)])
            _, gm = decode_npz(out_miss / "panel.npz", len(markers))
            self.assertFalse(np.any(gm == 1))
            np.testing.assert_array_equal(gm, np.where(g == 1, 3, g))
            # Check cM -> Morgan scaling on first marker
            first_m = float((out_miss / "markers.snp").read_text().splitlines()[0].split()[2])
            self.assertAlmostEqual(first_m, (markers[0][2] * 100.0 + 11.0) / 100.0, places=5)

            # --het-policy pseudo-haploid is deterministic with --seed and produces only {0, 2, 3}
            out_ph1 = root / "o_ph1"
            out_ph2 = root / "o_ph2"
            pack_panel.main(["--plink", str(root / "cm_src"), "--het-policy", "pseudo-haploid", "--seed", "77", "--out", str(out_ph1)])
            pack_panel.main(["--plink", str(root / "cm_src"), "--het-policy", "pseudo-haploid", "--seed", "77", "--out", str(out_ph2)])
            _, gp1 = decode_npz(out_ph1 / "panel.npz", len(markers))
            _, gp2 = decode_npz(out_ph2 / "panel.npz", len(markers))
            self.assertFalse(np.any(gp1 == 1))
            np.testing.assert_array_equal(gp1, gp2)

            # Custom --roster subsets, reorders, and overrides master_id / metadata
            roster = root / "roster.tsv"
            roster.write_text(
                "genetic_id\tmaster_id\trole\tdamage\n"
                "IND05\tM_FIVE\tPRIMARY\t1\n"
                "IND02\tM_TWO\tPRIMARY\t0\n",
                encoding="utf-8",
            )
            out_sub = root / "o_sub"
            pack_panel.main([
                "--plink", str(root / "cm_src"), "--roster", str(roster),
                "--het-policy", "keep", "--out", str(out_sub),
            ])
            sub_ids, gs = decode_npz(out_sub / "panel.npz", len(markers))
            self.assertEqual(sub_ids, ["IND05", "IND02"])
            np.testing.assert_array_equal(gs[0], g[5])
            np.testing.assert_array_equal(gs[1], g[2])
            self.assertIn("M_FIVE\tPRIMARY\t1", (out_sub / "panel.tsv").read_text())


if __name__ == "__main__":
    unittest.main()

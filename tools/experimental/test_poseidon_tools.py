"""Tests for tools/experimental/poseidon_to_roster.py and merge_panels.py."""
from __future__ import annotations

import csv
from hashlib import md5
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools" / "experimental"))
sys.path.insert(0, str(ROOT))

import merge_panels
import pack_panel
import poseidon_to_roster
from test_pack_panel import decode_npz, write_plink_fixture
from adaptive_kinship import panels as ak_panels


def _md5_bytes(data: bytes) -> str:
    return md5(data).hexdigest()


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


class TestPoseidonAndMergeTools(unittest.TestCase):
    def _build_poseidon_package(self, pkg_dir: Path, *, title: str, ids: list[str], markers, g, version: str = "3.0.0"):
        pkg_dir.mkdir(parents=True, exist_ok=True)
        prefix = pkg_dir / title
        write_plink_fixture(prefix, g, ids, markers)

        janno_path = pkg_dir / f"{title}.janno"
        ssf_path = pkg_dir / f"{title}.ssf"
        bib_path = pkg_dir / f"{title}.bib"

        y_col = "Y_Haplogroup" if version.startswith("3.") else "Y_Haplogroup_ISOGG"
        mat_col = "Source_Material" if version.startswith("3.") else "Source_Tissue"
        janno_header = [
            "Poseidon_ID", "Genetic_Sex", "Group_Name", "Alternative_IDs",
            "Relation_To", "Relation_Degree", "Relation_Type", "Collection_ID",
            "Country", "Location", "Site", "Latitude", "Longitude",
            "Date_Type", "Date_C14_Labnr", "Date_C14_Uncal_BP", "Date_C14_Uncal_BP_Err",
            "Date_BC_AD_Start", "Date_BC_AD_Median", "Date_BC_AD_Stop", "Date_Note",
            "MT_Haplogroup", y_col, mat_col, "Capture_Type", "UDG", "Library_Built",
            "Genotype_Ploidy", "Nr_SNPs", "Contamination", "Contamination_Meas",
            "Genetic_Source_Accession_IDs", "Publication",
        ]
        rows = []
        for idx, pid in enumerate(ids):
            sex = "F" if idx % 2 == 0 else "M"
            if idx == 0:
                # Female with high ANGSD (diploid XX — must be ignored) + clean Schmutzi
                contam, cmeas = "0.261;0.01", "ANGSD[v0.935];schmutzi"
                udg, nr_snps = "half", "650000"
                y_val, mt_val = "n/a", "K1a1b1a"
                d_start, d_med, d_stop, c14_bp = "1250", "1300", "1350", "n/a"
                rel_to, rel_deg, rel_type = ids[1], "second", "avuncular"
                alt_id, col_id = f"{title}_ALT0", "Grave 260"
            elif idx == 1:
                # Male UDG=minus with multi-branch pathPhynder Y edge & clean ANGSD
                contam, cmeas = "0.012;0.008", "ANGSD;schmutzi"
                udg, nr_snps = "minus", "420000"
                y_val, mt_val = "O2a2b2a2;O2a2b2a2b", "H2a5 (?)"
                d_start, d_med, d_stop, c14_bp = "n/a", "n/a", "n/a", "1842"
                rel_to, rel_deg, rel_type = ids[0], "second", "avuncular"
                alt_id, col_id = "n/a", "Grave 261"
            elif idx == 2:
                # Ultra-low coverage female filtered out when --min-snps 20000
                contam, cmeas = "0.09", "Schmutzi"
                udg, nr_snps = "plus", "8500"
                y_val, mt_val = "NA", "R2+13500"
                d_start, d_med, d_stop, c14_bp = "200", "250", "300", "n/a"
                rel_to, rel_deg, rel_type = "n/a", "n/a", "n/a"
                alt_id, col_id = "n/a", "Grave 262"
            elif idx == 3:
                # Male with elevated ANGSD contamination (> 0.05) and clean Y branch in tree
                contam, cmeas = "0.0885", "ANGSD[v0.935]"
                udg, nr_snps = "half", "500000"
                y_val, mt_val = "J-ZS4306", "U4a2"
                d_start, d_med, d_stop, c14_bp = "250", "300", "350", "n/a"
                rel_to, rel_deg, rel_type = "EXT999", "first", "parent_child"
                alt_id, col_id = "n/a", "Grave 263"
            else:
                contam, cmeas = "0.01", "schmutzi"
                udg, nr_snps = "half", "550000"
                y_val = "E-FGC56002" if sex == "M" else "n/a"
                mt_val = "H1a"
                d_start, d_med, d_stop, c14_bp = "200", "250", "300", "n/a"
                rel_to, rel_deg, rel_type = "n/a", "n/a", "n/a"
                alt_id, col_id = "n/a", f"Grave {300 + idx}"

            rows.append([
                pid, sex, "Test_Group", alt_id,
                rel_to, rel_deg, rel_type, col_id,
                "Poland", "Lublin", "Masłomęcz", "50.722", "23.893",
                "C14" if c14_bp != "n/a" else "contextual", "DeA-1" if c14_bp != "n/a" else "n/a",
                c14_bp, "20" if c14_bp != "n/a" else "n/a",
                d_start, d_med, d_stop, "n/a",
                mt_val, y_val, "petrous", "1240K", udg, "ds",
                "haploid", nr_snps, contam, cmeas,
                f"PRJEB99999;ERR0000{idx}", f"{title}Pub2026",
            ])

        with janno_path.open("w", encoding="utf-8", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(janno_header)
            w.writerows(rows)

        ssf_path.write_text(
            "poseidon_IDs\tudg\tlibrary_built\tsample_accession\tstudy_accession\trun_accession\t"
            "library_name\tlibrary_layout\tlibrary_strategy\tread_count\tsubmitted_ftp\tsubmitted_md5\t"
            "fastq_ftp\tfastq_bytes\tfastq_md5\n"
            f"{ids[0]};{ids[1]}\thalf\tds\tSAMEA1\tPRJEB99999\tERR00000\tL1\tPAIRED\tWGS\t100000\t"
            "ftp.sra.ebi.ac.uk/x.bam\tabcdef\tftp.sra.ebi.ac.uk/x.fq.gz\t12345\t012345\n",
            encoding="utf-8",
        )
        bib_path.write_text(
            "@article{Test2026,\n  title = {Test Study},\n  doi = {10.1234/test.2026.001}\n}\n",
            encoding="utf-8",
        )

        yml_text = (
            f"poseidonVersion: {version}\n"
            f"title: {title}\n"
            "description: 'A study of the ''test people'':\n"
            "  multi-line quoted description'\n"
            "contributor:\n"
            "- name: Jane Doe\n"
            "  email: jane@example.org\n"
            "packageVersion: 1.0.1\n"
            "lastModified: 2026-12-24\n"
            "genotypeData:\n"
            "  format: PLINK\n"
            f"  genoFile: {title}.bed\n"
            f"  genoFileChkSum: {_md5_bytes(Path(str(prefix) + '.bed').read_bytes())}\n"
            f"  snpFile: {title}.bim\n"
            f"  snpFileChkSum: {_md5_bytes(Path(str(prefix) + '.bim').read_bytes())}\n"
            f"  indFile: {title}.fam\n"
            f"  indFileChkSum: {_md5_bytes(Path(str(prefix) + '.fam').read_bytes())}\n"
            "  snpSet: 1240K\n"
            f"jannoFile: {title}.janno\n"
            f"jannoFileChkSum: {_md5_bytes(janno_path.read_bytes())}\n"
            f"sequencingSourceFile: {title}.ssf\n"
            f"sequencingSourceFileChkSum: {_md5_bytes(ssf_path.read_bytes())}\n"
            f"bibFile: {title}.bib\n"
            f"bibFileChkSum: {_md5_bytes(bib_path.read_bytes())}\n"
        )
        (pkg_dir / "POSEIDON.yml").write_text(yml_text, encoding="utf-8")
        return pkg_dir

    def test_poseidon_to_roster_parsing_checksums_catalog_and_trees_lint(self):
        rng = np.random.default_rng(42)
        ids = [f"PS{i:02d}" for i in range(8)]
        markers = [(f"rs_{c}_{j}", c, 0.02 * (j + 1), 100000 + 25000 * j, "A", "G")
                   for c in range(1, 23) for j in range(5)]
        g = rng.choice(np.array([0, 2, 3], dtype=np.uint8), size=(len(ids), len(markers)), p=[0.45, 0.45, 0.10])

        with TemporaryDirectory() as td:
            root = Path(td)
            pkg = self._build_poseidon_package(root / "pkg_v2", title="2026_Test_Pkg", ids=ids, markers=markers, g=g, version="2.7.1")

            # Build mock catalog & trees.tsv
            cat = root / "catalog"
            (cat / "context" / "medieval_nw_europe").mkdir(parents=True)
            (cat / "merged.jsonl").write_text(
                json.dumps({"kind": "person", "id": "PCA0113.SG", "networks": ["medieval_nw_europe"],
                            "site": "Maslomecz (Lublin Voivodeship)", "mean_ce": 300.0}) + "\n"
                + json.dumps({"kind": "person", "id": "2026_Test_Pkg_ALT0.AG", "source_networks": ["carpathian_migration"],
                              "site": "OtherSite", "mean_ce": 1300.0}) + "\n",
                encoding="utf-8",
            )
            (cat / "identities.tsv").write_text(
                "id\tnetworks\tmaster_id\tskeletal_code\tassay\tmean_ce\tsite\n"
                "PCA0113.SG\tmedieval_nw_europe\tPCA0113\tGrave 260\tShotgun\t300.0\tMaslomecz (Lublin Voivodeship)\n",
                encoding="utf-8",
            )
            trees_p = root / "trees.tsv"
            trees_p.write_text(
                "system\tbranch\tparent\tdepth\n"
                "Y\tJ-ZS4306\tJ-M267\t5\n"
                "Y\tE-FGC56002\tE-PF1952\t6\n"
                "mt\tK1a1b1a\tK1a1b1\t4\n"
                "mt\tU4a2\tU4a\t3\n"
                "mt\tR2\tR\t2\n"
                "mt\tH1a\tH1\t3\n",
                encoding="utf-8",
            )

            out = root / "meta_out"
            rc = poseidon_to_roster.main([
                "--package", str(pkg),
                "--min-snps", "20000",
                "--catalog", str(cat),
                "--trees", str(trees_p),
                "--out", str(out),
            ])
            self.assertEqual(rc, 0)

            roster = {r["genetic_id"]: r for r in _read_tsv(out / "roster.tsv")}
            excluded = _read_tsv(out / "excluded.tsv")
            self.assertEqual(len(roster), 7)
            self.assertEqual([r["genetic_id"] for r in excluded], ["PS02"])

            # Female ANGSD=0.261 ignored (not flagged as contamination); male ANGSD=0.0885 flagged
            self.assertIn("female_XX_ignored", roster["PS00"]["contam_summary"])
            self.assertNotIn("contam_angsd", roster["PS00"]["qc_flags"])
            self.assertIn("contam_angsd=0.0885", roster["PS03"]["qc_flags"])

            # UDG=minus -> tv_only_guard=1, missing calibrated dates flagged, multi-branch Y & provisional mt flagged
            self.assertEqual(roster["PS01"]["tv_only_guard"], "1")
            self.assertIn("udg_minus_tv_only", roster["PS01"]["qc_flags"])
            self.assertIn("missing_calibrated_dates", roster["PS01"]["qc_flags"])
            self.assertIn("y_multi_branch", roster["PS01"]["qc_flags"])
            self.assertIn("mt_provisional", roster["PS01"]["qc_flags"])
            self.assertEqual(roster["PS01"]["y_source_col"], "Y_Haplogroup_ISOGG")

            # Relations deduplicated symmetrically + external target detected
            rels = _read_tsv(out / "relations.tsv")
            self.assertEqual(len(rels), 2)
            by_pair = {(r["a"], r["b"]): r for r in rels}
            self.assertEqual(by_pair[("PS00", "PS01")]["target_in_package"], "1")
            self.assertEqual(by_pair[("EXT999", "PS03")]["target_in_package"], "0")

            # SSF exploded across semicolon-separated poseidon_IDs
            ssf_rows = _read_tsv(out / "sequencing_runs.tsv")
            self.assertEqual([r["poseidon_id"] for r in ssf_rows], ["PS00", "PS01"])
            self.assertEqual(ssf_rows[0]["run_accession"], "ERR00000")

            # Catalog identity audit caught both alias match (ALT_DUP0 -> ALT_DUP0.AG, source_networks) and site+grave match (Grave 260 -> PCA0113.SG, networks)
            id_audit = _read_tsv(out / "identity_audit.tsv")
            ps00_hits = {(r["match_type"], r["catalog_id"], r["catalog_networks"]) for r in id_audit if r["poseidon_id"] == "PS00"}
            self.assertIn(("alias_or_master_match", "2026_Test_Pkg_ALT0.AG", "carpathian_migration"), ps00_hits)
            self.assertIn(("site_skeletal_match", "PCA0113.SG", "medieval_nw_europe"), ps00_hits)

            # Trees linter classified known, multi_branch, provisional, and base_in_tree (R2+13500 -> R2)
            lint = {(r["genetic_id"], r["system"]): r for r in _read_tsv(out / "lineage_lint.tsv")}
            self.assertEqual(lint[("PS03", "Y")]["status"], "known_tree_branch")
            self.assertEqual(lint[("PS01", "Y")]["status"], "multi_branch")
            self.assertEqual(lint[("PS01", "mt")]["status"], "provisional")
            self.assertEqual(lint[("PS02", "mt")]["status"], "unmapped_label")
            self.assertEqual(lint[("PS02", "mt")]["note"], "base_in_tree:R2")

            # Manifest records DOI and md5_ok
            mf = _read_tsv(out / "poseidon_manifest.tsv")
            self.assertTrue(any(r["name"] == "dois" and r["value"] == "10.1234/test.2026.001" for r in mf))
            self.assertTrue(all(r["md5_status"] == "md5_ok" for r in mf if r["kind"] == "file" and r["name"] != "poseidon_yml"))

            # Fail-closed on corrupted MD5 checksum
            (pkg / "2026_Test_Pkg.bib").write_text("tampered\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "MD5 mismatch"):
                poseidon_to_roster.main(["--package", str(pkg), "--out", str(root / "bad_out")])

    def test_end_to_end_poseidon_pack_merge_and_adaptive_kinship_load(self):
        rng = np.random.default_rng(7)
        markers = [(f"rs_{c}_{j}", c, 0.02 * (j + 1), 100000 + 25000 * j, "A", "C" if j % 2 else "G")
                   for c in range(1, 23) for j in range(10)]
        m = len(markers)
        ids_a = [f"A{i:02d}" for i in range(9)]
        ids_b = [f"B{i:02d}" for i in range(9)]
        g_a = rng.choice(np.array([0, 2, 3], dtype=np.uint8), size=(len(ids_a), m), p=[0.45, 0.45, 0.10])
        g_b = rng.choice(np.array([0, 2, 3], dtype=np.uint8), size=(len(ids_b), m), p=[0.45, 0.45, 0.10])

        with TemporaryDirectory() as td:
            root = Path(td)
            target_snp = root / "target.snp"
            with target_snp.open("w", encoding="utf-8") as f:
                for sid, c, morgans, bp, a1, a2 in markers:
                    f.write(f"{sid} {c} {morgans:.6f} {bp} {a1} {a2}\n")

            pkg_a = self._build_poseidon_package(root / "pkg_a", title="PkgA", ids=ids_a, markers=markers, g=g_a, version="3.0.0")
            pkg_b = self._build_poseidon_package(root / "pkg_b", title="PkgB", ids=ids_b, markers=markers, g=g_b, version="2.7.1")

            # Convert both via poseidon_to_roster -> pack_panel onto shared target_snp
            poseidon_to_roster.main(["--package", str(pkg_a), "--min-snps", "20000", "--out", str(root / "meta_a")])
            poseidon_to_roster.main(["--package", str(pkg_b), "--min-snps", "20000", "--out", str(root / "meta_b")])

            pack_panel.main([
                "--plink", str(pkg_a / "PkgA"), "--target-snp", str(target_snp),
                "--roster", str(root / "meta_a" / "roster.tsv"), "--out", str(root / "bun_a"),
            ])
            pack_panel.main([
                "--plink", str(pkg_b / "PkgB"), "--target-snp", str(target_snp),
                "--roster", str(root / "meta_b" / "roster.tsv"), "--out", str(root / "bun_b"),
            ])

            # Merge both packed bundles
            merged_dir = root / "merged_ab"
            rc = merge_panels.main([
                "--bundle", str(root / "bun_a"),
                "--bundle", str(root / "bun_b"),
                "--labels", "cohort_a,cohort_b",
                "--out", str(merged_dir),
            ])
            self.assertEqual(rc, 0)

            # Verify bit-for-bit genotypes and full Adaptive Kinship load + moments()
            exp_ids = [x for x in ids_a if x != "A02"] + [x for x in ids_b if x != "B02"]
            exp_g = np.vstack([g_a[[i for i, x in enumerate(ids_a) if x != "A02"]],
                               g_b[[i for i, x in enumerate(ids_b) if x != "B02"]]])
            got_ids, got_g = decode_npz(merged_dir / "panel.npz", m)
            self.assertEqual(got_ids, exp_ids)
            np.testing.assert_array_equal(got_g, exp_g)

            panel = ak_panels.load_panel(merged_dir / "panel.tsv", merged_dir / "panel.npz", merged_dir / "markers.snp")
            self.assertEqual(len(panel.rows), len(exp_ids))
            self.assertEqual(panel.rows[0]["source_bundle"], "cohort_a")
            self.assertEqual(panel.rows[-1]["source_bundle"], "cohort_b")
            moms = ak_panels.moments(panel)
            self.assertEqual(moms.shape, (3, 2, 3, len(exp_ids), len(exp_ids)))

            # Fail-closed on duplicate genetic_id by default, and allow --on-duplicate-id keep-first
            with self.assertRaisesRegex(ValueError, "Duplicate genetic_id"):
                merge_panels.main([
                    "--bundle", str(root / "bun_a"), "--bundle", str(root / "bun_a"),
                    "--out", str(root / "dup_fail"),
                ])
            dup_ok = root / "dup_ok"
            merge_panels.main([
                "--bundle", str(root / "bun_a"), "--bundle", str(root / "bun_a"),
                "--on-duplicate-id", "keep-first", "--out", str(dup_ok),
            ])
            dedup_ids, _ = decode_npz(dup_ok / "panel.npz", m)
            self.assertEqual(dedup_ids, [x for x in ids_a if x != "A02"])

            # Fail-closed on colliding PRIMARY master_id across distinct genetic_ids
            dup_mid_roster = root / "dup_mid.tsv"
            dup_mid_roster.write_text(
                "genetic_id\tmaster_id\trole\n"
                "B00\tPkgA_ALT0\tPRIMARY\n"
                "B01\tB01\tPRIMARY\n",
                encoding="utf-8",
            )
            pack_panel.main([
                "--plink", str(pkg_b / "PkgB"), "--target-snp", str(target_snp),
                "--roster", str(dup_mid_roster), "--out", str(root / "bun_b_col"),
            ])
            with self.assertRaisesRegex(ValueError, "Duplicate PRIMARY master_id"):
                merge_panels.main([
                    "--bundle", str(root / "bun_a"), "--bundle", str(root / "bun_b_col"),
                    "--out", str(root / "mid_fail"),
                ])

            # Fail-closed on mismatched marker grid
            bad_snp = root / "bad_target.snp"
            bad_snp.write_text("\n".join(target_snp.read_text().splitlines()[:-1]) + "\n", encoding="utf-8")
            pack_panel.main([
                "--plink", str(pkg_b / "PkgB"), "--target-snp", str(bad_snp),
                "--roster", str(root / "meta_b" / "roster.tsv"), "--out", str(root / "bun_b_diff"),
            ])
            with self.assertRaisesRegex(ValueError, "Marker grid mismatch"):
                merge_panels.main([
                    "--bundle", str(root / "bun_a"), "--bundle", str(root / "bun_b_diff"),
                    "--out", str(root / "grid_fail"),
                ])


if __name__ == "__main__":
    unittest.main()

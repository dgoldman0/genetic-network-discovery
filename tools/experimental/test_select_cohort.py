"""Unit tests for tools/experimental/select_cohort.py."""
from __future__ import annotations

import csv
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

TOOLS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TOOLS_DIR.parents[1]
for p in (str(TOOLS_DIR), str(REPO_ROOT)):
    if p not in sys.path:
        sys.path.insert(0, p)

import format_network as fn
import prescreen_global as pg
import select_cohort as sc
from genetic_network.lineages.evidence import Evidence, digest as lin_digest, read as lin_read
from genetic_network.lineages.projection import project as lin_project
from genetic_network.lineages.sweep import sweep as lin_sweep
from genetic_network.loci import report as loci_report
from genetic_network.model import Panel, encode as model_encode
from genetic_network.pedigrees.search import Layer


def _pack_rows(geno_0123: np.ndarray) -> np.ndarray:
    """Pack (N, M) uint8 array in {0, 1, 2, 3} into MSB-first 2-bit bytes."""
    n, m = geno_0123.shape
    n_bytes = (m + 3) // 4
    pad = n_bytes * 4 - m
    if pad:
        padded = np.hstack([geno_0123, np.full((n, pad), 3, dtype=np.uint8)])
    else:
        padded = geno_0123
    b = padded.reshape(n, n_bytes, 4)
    return ((b[:, :, 0] << 6) | (b[:, :, 1] << 4) | (b[:, :, 2] << 2) | b[:, :, 3]).astype(np.uint8)


def _make_synthetic_bundle(
    out_dir: Path,
    rows: list[dict[str, str]],
    geno: np.ndarray,
    n_snps: int = 16,
) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    snp_lines = []
    for k in range(n_snps):
        c = 1 + (k % 22)
        cm = 0.01 * (k + 1)
        bp = 1_000_000 + k * 100_000
        a1, a2 = ("A", "C") if k % 2 == 0 else ("C", "T")
        snp_lines.append(f"rs{k + 1} {c} {cm:.4f} {bp} {a1} {a2}\n")
    snp_p = out_dir / "markers.snp"
    snp_p.write_text("".join(snp_lines), encoding="utf-8")
    snp_sha = sc.file_sha256(snp_p)

    fields = list(rows[0].keys())
    with (out_dir / "panel.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    pmat = _pack_rows(geno)
    np.savez(
        out_dir / "panel.npz",
        genetic_id=np.array([r["genetic_id"] for r in rows], dtype="U"),
        packed_mat=pmat,
        snp_sha256=snp_sha,
    )
    return out_dir


class SelectCohortTests(unittest.TestCase):
    def test_reviewed_cohort_and_subset_binding(self):
        from genetic_network.chronology import read_dates
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "graph.jsonl"
            records = [dict(kind="panel", name="example", schema=1, min_cm=4, build="test")]
            records.extend(dict(kind="person", id=x, mean_ce=800, date="750-850 CE",
                                assay=x, review="none", root=True, reserved=False) for x in "ABC")
            source.write_text("".join(model_encode(r)+"\n" for r in records))
            release = Panel.read(source).digest
            dates = root / "dates.tsv"
            dates.write_text("release\tperson\tkind\tearly\tlate\tage_min\tage_max\tsource\n"
                             f"{release}\tA\tburial\t-800\t-700\t0\t100\ttest\n"
                             f"{release}\tB\thold\tNA\tNA\tNA\tNA\ttest\n")
            def run(name, year, *options):
                spec = root / "spec.json"
                spec.write_text(json.dumps(dict(cohort_schema=1, name="example", roles=[
                    dict(role="focal", where=dict(date_overlap=[year, year]))])))
                out = root / name
                sc.main(["graph", "--spec", str(spec), "--panel", str(source),
                         "--out", str(out), *options])
                return Panel.read(out / "panel.jsonl")
            self.assertEqual(set(run("old", 800).people), set("ABC"))
            opts = ["--date-source", "burial", "--dates", str(dates)]
            self.assertEqual(set(run("recent", 800, *opts).people), {"C"})
            new = run("early", -700, *opts)
            self.assertEqual(set(new.people), {"A"})
            row, = read_dates(root / "early/date_overrides.tsv")
            self.assertEqual(row["release"], new.digest)
            self.assertEqual(row["person"], "A")
            self.assertEqual(set(run("birth", -900, "--date-source", "birth", "--dates",
                                     str(dates)).people), {"A"})
            dates.write_text(dates.read_text().replace(release, new.digest))
            with self.assertRaisesRegex(ValueError, "Different calendar"):
                run("bad", 800, *opts)

    def test_bundle_metadata_filters_and_group_cap_preserve_exact_genotypes(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            rng = np.random.default_rng(7)
            rows = [
                dict(genetic_id="S1", master_id="M1", role="PRIMARY", site="Mtwapa", country="Kenya", mean_ce="1400", snps="500000", tv_only_guard="0"),
                dict(genetic_id="S2", master_id="M2", role="PRIMARY", site="Mtwapa", country="Kenya", mean_ce="1450", snps="300000", tv_only_guard="0"),
                dict(genetic_id="S3", master_id="M3", role="PRIMARY", site="Mtwapa", country="Kenya", mean_ce="1500", snps="100000", tv_only_guard="0"),
                dict(genetic_id="S4", master_id="M4", role="PRIMARY", site="Kilwa", country="Tanzania", mean_ce="1350", snps="450000", tv_only_guard="0"),
                dict(genetic_id="S5", master_id="M5", role="PRIMARY", site="Soqotra", country="Yemen", mean_ce="1200", snps="400000", tv_only_guard="0"),
                dict(genetic_id="S6", master_id="M6", role="PRIMARY", site="DamageSite", country="Kenya", mean_ce="1420", snps="600000", tv_only_guard="1"),
            ]
            geno = rng.choice(np.array([0, 2, 3], dtype=np.uint8), size=(len(rows), 16))
            bdir = _make_synthetic_bundle(root / "master_bundle", rows, geno)

            mem_p = root / "membership.tsv"
            mem_p.write_text(
                "id\tpanels\n"
                "S1\tswahili_coast\nS2\tswahili_coast\nS3\tswahili_coast\n"
                "S4\tswahili_coast\nS5\tmiddle_east\nS6\tswahili_coast\n",
                encoding="utf-8",
            )

            spec_p = root / "spec.json"
            spec_p.write_text(json.dumps({
                "cohort_schema": 1,
                "name": "Mtwapa-capped Swahili cohort",
                "roles": [
                    {
                        "role": "focal",
                        "where": {
                            "panels_any": ["swahili_coast"],
                            "columns_not_in": {"tv_only_guard": ["1"]},
                            "ranges": {"mean_ce": [1000, 1600], "snps": [50000, None]},
                        },
                        "cap": {
                            "group_col": "site",
                            "max_per_group": 2,
                            "order_by": "snps",
                            "descending": True,
                        },
                    },
                    {
                        "role": "anchor",
                        "where": {"panels_any": ["middle_east"]},
                    },
                ],
            }), encoding="utf-8")

            out = root / "cohort_out"
            rc = sc.main([
                "bundle",
                "--bundle", str(bdir),
                "--membership", str(mem_p),
                "--spec", str(spec_p),
                "--out", str(out),
            ])
            self.assertEqual(rc, 0)

            # Should keep S1, S2 (top 2 Mtwapa by snps, dropping S3), S4 (Kilwa), and S5 (anchor); S6 excluded by tv_only_guard
            out_rows, smap, G_loaded, digests, n_het = pg.load_packed_bundle(out, exclude_regions=False)
            self.assertEqual([r["genetic_id"] for r in out_rows], ["S1", "S2", "S4", "S5"])
            self.assertEqual([r["cohort_role"] for r in out_rows], ["focal", "focal", "focal", "anchor"])
            self.assertEqual(n_het, 0)
            self.assertEqual(digests["markers.snp"], sc.file_sha256(bdir / "markers.snp"))

            # Exact genotype parity check on packed bytes
            with np.load(bdir / "panel.npz", allow_pickle=False) as z0, np.load(out / "panel.npz", allow_pickle=False) as z1:
                np.testing.assert_array_equal(z1["packed_mat"], z0["packed_mat"][[0, 1, 3, 4]])
                self.assertEqual(str(z1["snp_sha256"]), str(z0["snp_sha256"]))

    def test_pair_centered_neighbors_respects_ratios_and_holds(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            ids = ["A", "B", "N_close_kin", "N_held", "N1", "N2_kin_of_N1", "N3", "FAR"]
            rows = [dict(genetic_id=g, master_id=g, role="PRIMARY", tv_only_guard="0") for g in ids]
            geno = np.zeros((len(ids), 16), dtype=np.uint8)
            bdir = _make_synthetic_bundle(root / "bundle", rows, geno)
            snp_sha = sc.file_sha256(bdir / "markers.snp")

            # Coordinates around focal pair A=(-0.1, 0), B=(+0.1, 0)
            emb = np.array([
                [-0.10, 0.00],  # A
                [+0.10, 0.00],  # B
                [0.00, 0.05],   # N_close_kin (closest, but r_all to A is 0.85 < min_ratio)
                [0.00, 0.08],   # N_held (held duplicate with B in pedigrees.jsonl)
                [0.00, 0.15],   # N1 (valid #1)
                [0.00, 0.18],   # N2_kin_of_N1 (r_all to N1 is 0.80 < mutual_min_ratio)
                [0.00, 0.25],   # N3 (valid #2)
                [5.00, 5.00],   # FAR (beyond max_distance=1.0)
            ], dtype=np.float32)
            r_all = np.ones((len(ids), len(ids)), dtype=np.float32)
            r_all[0, 2] = r_all[2, 0] = 0.85  # A x N_close_kin
            r_all[4, 5] = r_all[5, 4] = 0.80  # N1 x N2_kin_of_N1

            emb_p = root / "embedding.npz"
            np.savez(emb_p, genetic_id=np.array(ids, dtype="U"), snp_sha256=snp_sha, embedding=emb, r_all=r_all)

            ped_p = root / "pedigrees.jsonl"
            ped_p.write_text(
                json.dumps(dict(
                    kind="arm", release="0" * 64, a="B", b="N_held", evidence="hold",
                    markers=None, detection=None, copy="unknown", parent="unknown", source="dup_test",
                )) + "\n",
                encoding="utf-8",
            )

            spec_p = root / "pair_spec.json"
            spec_p.write_text(json.dumps({
                "cohort_schema": 1,
                "name": "Pair-centered A x B cohort",
                "roles": [
                    {"role": "focal", "where": {"ids": ["A", "B"]}},
                    {
                        "role": "background",
                        "neighbors": {
                            "seeds": "role:focal",
                            "mode": "mean",
                            "k": 5,
                            "max_distance": 1.0,
                            "min_ratio": 0.95,
                            "mutual_min_ratio": 0.95,
                            "exclude_held": True,
                        },
                    },
                ],
            }), encoding="utf-8")

            out = root / "pair_out"
            rc = sc.main([
                "bundle",
                "--bundle", str(bdir),
                "--embedding", str(emb_p),
                "--pedigrees", str(ped_p),
                "--spec", str(spec_p),
                "--out", str(out),
            ])
            self.assertEqual(rc, 0)

            with (out / "cohort_members.tsv").open(encoding="utf-8") as f:
                members = list(csv.DictReader(f, delimiter="\t"))
            self.assertEqual([(m["id"], m["cohort_role"]) for m in members], [
                ("A", "focal"),
                ("B", "focal"),
                ("N1", "background"),
                ("N3", "background"),
            ])

    def test_union_graph_materializes_standalone_lineages_and_prunes_projection(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            reg = root / "registry"
            (reg / "context" / "net_a").mkdir(parents=True)
            (reg / "context" / "net_b").mkdir(parents=True)
            (reg / "context" / "merged").mkdir(parents=True)

            # Build two source panels (net_a: P1, P2, P_drop; net_b: P2 [overlap], P3)
            def _write_jsonl(path: Path, recs: list[dict]) -> str:
                path.write_text("".join(model_encode(r) + "\n" for r in recs), encoding="utf-8")
                return Panel.read(path).digest

            src_sha = "a" * 64
            cw_sha = "b" * 64

            net_a_recs = [
                dict(kind="panel", schema=1, name="Net A", build="GRCh37", min_cm="4"),
                dict(kind="person", id="P1", master_id="M1", mean_ce=500, date="450-550 CE", assay="1240k", review="none", root=True, reserved=False),
                dict(kind="person", id="P2", master_id="M2", mean_ce=520, date="470-570 CE", assay="1240k", review="none", root=True, reserved=False),
                dict(kind="person", id="P_drop", master_id="MD", mean_ce=510, date="460-560 CE", assay="1240k", review="none", root=True, reserved=False),
                dict(kind="link", a="P1", b="P2", span=[1, 1000000, 20000000, "10", "25"], ref="net_a/p1_p2"),
            ]
            dig_a = _write_jsonl(reg / "net_a.jsonl", net_a_recs)

            net_b_recs = [
                dict(kind="panel", schema=1, name="Net B", build="GRCh37", min_cm="4"),
                dict(kind="person", id="P2", master_id="M2", mean_ce=520, date="470-570 CE", assay="1240k", review="none", root=True, reserved=False),
                dict(kind="person", id="P3", master_id="M3", mean_ce=540, date="490-590 CE", assay="1240k", review="none", root=True, reserved=False),
            ]
            dig_b = _write_jsonl(reg / "net_b.jsonl", net_b_recs)

            # Union merged.jsonl with modern participant + entry on P1 and cross-map tag on link
            merged_recs = [
                dict(kind="panel", schema=1, name="Merged", build="GRCh37", min_cm="4", protocol="source-labelled-union-v1"),
                dict(kind="person", id="P1", master_id="M1", mean_ce=500, date="450-550 CE", assay="1240k", review="none", root=True, reserved=False, networks=["net_a"]),
                dict(kind="person", id="P2", master_id="M2", mean_ce=520, date="470-570 CE", assay="1240k", review="none", root=True, reserved=False, networks=["net_a", "net_b"]),
                dict(kind="person", id="P_drop", master_id="MD", mean_ce=510, date="460-560 CE", assay="1240k", review="none", root=True, reserved=False, networks=["net_a"]),
                dict(kind="person", id="P3", master_id="M3", mean_ce=540, date="490-590 CE", assay="1240k", review="none", root=True, reserved=False, networks=["net_b"]),
                dict(kind="participant", id="MOD1"),
                dict(kind="participant", id="MOD2"),
                dict(kind="entry", seed="S_MOD", a="MOD1", b="MOD2", origin="P1", span=[1, 1000000, 15000000, "10", "22"]),
                dict(kind="link", a="P1", b="P2", span=[1, 1000000, 20000000, "10", "25"], ref="net_a/p1_p2", network="net_a"),
            ]
            dig_m = _write_jsonl(reg / "merged.jsonl", merged_recs)

            (reg / "membership.tsv").write_text(
                "id\tpanels\nP1\tnet_a\nP2\tnet_a,net_b\nP_drop\tnet_a\nP3\tnet_b\n",
                encoding="utf-8",
            )

            # Source lineages: P2 observation repeated in both net_a and net_b; P_drop uses a distinct markers origin
            obs_p1 = dict(kind="observation", person="P1", system="Y", assay="1240k", id="P1/Y", source="AADR", source_sha256=src_sha, method="archive", tree=None, version=None, branch="R-M269", resolution="archive", support="reported", flags=[])
            obs_p2 = dict(kind="observation", person="P2", system="Y", assay="1240k", id="P2/Y", source="AADR", source_sha256=src_sha, method="archive", tree=None, version=None, branch="R-L51", resolution="archive", support="reported", flags=[])
            obs_pdrop = dict(kind="observation", person="P_drop", system="Y", assay="1240k", id="P_drop/Y", source="BAM", source_sha256=src_sha, method="markers", tree="YFull", version="12.03", branch="R-M269", resolution="bam", support="supported", flags=[])
            obs_p3 = dict(kind="observation", person="P3", system="Y", assay="1240k", id="P3/Y", source="Poseidon", source_sha256=src_sha, method="archive", tree=None, version=None, branch="R1b1a1b", resolution="isogg", support="reported", flags=[])

            (reg / "context" / "net_a" / "lineages.jsonl").write_text(
                "".join(model_encode(r) + "\n" for r in [
                    dict(kind="lineages", schema=1, release=dig_a),
                    obs_p1, obs_p2, obs_pdrop,
                ]),
                encoding="utf-8",
            )
            (reg / "context" / "net_b" / "lineages.jsonl").write_text(
                "".join(model_encode(r) + "\n" for r in [
                    dict(kind="lineages", schema=1, release=dig_b),
                    obs_p2, obs_p3,
                ]),
                encoding="utf-8",
            )
            (reg / "context" / "merged" / "lineages.jsonl").write_text(
                "".join(model_encode(r) + "\n" for r in [
                    dict(kind="lineages", schema=1, release=dig_m),
                    dict(kind="mapping", network="net_a", source_release=dig_a, target_release=dig_m,
                         people={"P1": "P1", "P2": "P2", "P_drop": "P_drop"}, source="membership.tsv", source_sha256=src_sha),
                    dict(kind="mapping", network="net_b", source_release=dig_b, target_release=dig_m,
                         people={"P2": "P2", "P3": "P3"}, source="membership.tsv", source_sha256=src_sha),
                ]),
                encoding="utf-8",
            )

            # Merged pedigrees
            (reg / "context" / "merged" / "pedigrees.jsonl").write_text(
                "".join(model_encode(r) + "\n" for r in [
                    dict(kind="birth", release=dig_m, person="P1", early=400, late=550, sex="M", source="C14"),
                    dict(kind="birth", release=dig_m, person="P2", early=420, late=570, sex="M", source="C14"),
                    dict(kind="birth", release=dig_m, person="P_drop", early=410, late=560, sex="M", source="C14"),
                    dict(kind="birth", release=dig_m, person="P3", early=440, late=590, sex="M", source="C14"),
                    dict(kind="arm", release=dig_m, a="P1", b="P2", evidence="screen_segment", markers=100000, detection=None, copy="unknown", parent="unknown", source="net_a"),
                    dict(kind="arm", release=dig_m, a="P1", b="P_drop", evidence="lead", markers=100000, detection=None, copy="unknown", parent="unknown", source="net_a"),
                ]),
                encoding="utf-8",
            )

            # Merged projection with TWO origins (archive/reported + markers/supported for P_drop) AND crosswalk for P3!
            merged_panel = Panel.read(reg / "merged.jsonl")
            merged_ev = Evidence(
                merged_panel,
                lin_read(reg / "context" / "merged" / "lineages.jsonl"),
                sources={
                    "net_a": (Panel.read(reg / "net_a.jsonl"), lin_read(reg / "context" / "net_a" / "lineages.jsonl")),
                    "net_b": (Panel.read(reg / "net_b.jsonl"), lin_read(reg / "context" / "net_b" / "lineages.jsonl")),
                },
            )
            k_p1 = lin_digest([src_sha, "P1/Y"])
            k_p2 = lin_digest([src_sha, "P2/Y"])
            k_pdrop = lin_digest([src_sha, "P_drop/Y"])
            k_p3 = lin_digest([src_sha, "P3/Y"])

            proj_recs = [
                dict(kind="projection", schema=1, release=dig_m, observations_sha256=lin_digest(merged_ev.observations)),
                dict(kind="tree", system="Y", tree="YFull", version="14",
                     parents={"ROOT": None, "R-M269": "ROOT", "R-L51": "R-M269"},
                     aliases={}, source="YFull14", source_sha256=src_sha),
                dict(
                    kind="project", system="Y", tree="YFull", version="14",
                    observations={k_p1: "R-M269", k_p2: "R-L51", k_pdrop: "R-M269"},
                    crosswalk={k_p3: "R-M269"},
                    crosswalk_source="isogg_cw.tsv",
                    crosswalk_sha256=cw_sha,
                    origins=[
                        dict(method="archive", support="reported", tree=None, version=None),
                        dict(method="markers", support="supported", tree="YFull", version="12.03"),
                    ],
                ),
            ]
            (reg / "context" / "merged" / "projection.jsonl").write_text(
                "".join(model_encode(r) + "\n" for r in proj_recs), encoding="utf-8"
            )
            # Sanity-check our synthetic merged projection is itself valid
            lin_project(merged_panel, merged_ev, lin_read(reg / "context" / "merged" / "projection.jsonl"))

            # Now select cohort keeping P1, P2, P3 (dropping P_drop -> markers/supported origin must be pruned!)
            spec_p = root / "graph_spec.json"
            spec_p.write_text(json.dumps({
                "cohort_schema": 1,
                "name": "Cross-panel P1-P2-P3 cohort",
                "roles": [
                    {"role": "focal", "where": {"ids": ["P1", "P2"]}},
                    {"role": "anchor", "where": {"panels_any": ["net_b"]}},
                ],
                "graph": {"include_participants": True},
            }), encoding="utf-8")

            out = root / "graph_cohort"
            rc = sc.main(["graph", "--registry", str(reg), "--spec", str(spec_p), "--out", str(out)])
            self.assertEqual(rc, 0)

            # Verify every single Discovery loader accepts the extracted standalone cohort unchanged!
            c_panel = Panel.read(out / "panel.jsonl")
            self.assertEqual(set(c_panel.people), {"P1", "P2", "P3"})
            self.assertEqual(c_panel.modern, {"MOD1", "MOD2"})
            self.assertEqual(len(c_panel.entries), 1)
            self.assertEqual(len(c_panel.links), 1)
            # Cross-map link network tag preserved; person["networks"] moved to source_networks
            self.assertEqual(c_panel.link_sources[c_panel.links[0]], "net_a")
            self.assertNotIn("networks", c_panel.people["P2"])
            self.assertEqual(c_panel.people["P2"]["source_networks"], ["net_a", "net_b"])

            c_layer = Layer(c_panel, lin_read(out / "pedigrees.jsonl"))
            self.assertEqual(set(c_layer.births), {"P1", "P2", "P3"})
            self.assertEqual(set(c_layer.evidence), {("P1", "P2")})

            # Standalone Evidence requires ZERO external --source arguments!
            c_ev = Evidence(c_panel, lin_read(out / "lineages.jsonl"))
            self.assertEqual(len(c_ev.observations), 3)  # P2 deduplicated once across net_a & net_b!

            # Pruned projection must validate (markers/supported origin cleanly removed)
            lin_project(c_panel, c_ev, lin_read(out / "projection.jsonl"))
            self.assertEqual(c_ev.projected[k_p3]["branch"], "R-M269")

            # Run loci + lineage sweep directly on the cohort
            ped_rows = lin_read(out / "pedigrees.jsonl")
            loci_res = loci_report(c_panel, records=ped_rows)
            self.assertEqual(len(loci_res["loci"][0]), 1)
            sweep_res = lin_sweep(
                c_panel,
                lin_read(out / "lineages.jsonl"),
                records=ped_rows,
                projection=lin_read(out / "projection.jsonl"),
                max_gap=180,
            )
            # P1 (R-M269), P2 (R-L51 descendant of R-M269), and P3 (crosswalked to R-M269) all match on Y!
            self.assertEqual(len(sweep_res["matches"][0]), 3)

    def test_both_mode_sync_strict_vs_intersection_and_fail_closed_guards(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            # Bundle has P1..P4, P_bundle_only; Graph has P1..P4, P_graph_only
            rows = [
                dict(genetic_id="P1", master_id="M1", role="PRIMARY"),
                dict(genetic_id="P2", master_id="M2", role="PRIMARY"),
                dict(genetic_id="P3", master_id="M3", role="PRIMARY"),
                dict(genetic_id="P4", master_id="M4", role="PRIMARY"),
                dict(genetic_id="P_bundle_only", master_id="MB", role="PRIMARY"),
            ]
            bdir = _make_synthetic_bundle(root / "bundle", rows, np.zeros((5, 16), dtype=np.uint8))

            panel_p = root / "panel.jsonl"
            panel_p.write_text(
                "".join(model_encode(r) + "\n" for r in [
                    dict(kind="panel", schema=1, name="G", build="GRCh37", min_cm="4"),
                    dict(kind="person", id="P1", master_id="M1", mean_ce=500, date="450-550 CE", assay="1240k", review="none", root=True, reserved=False),
                    dict(kind="person", id="P2", master_id="M2", mean_ce=510, date="460-560 CE", assay="1240k", review="none", root=True, reserved=False),
                    dict(kind="person", id="P3", master_id="M3", mean_ce=515, date="465-565 CE", assay="1240k", review="none", root=True, reserved=False),
                    dict(kind="person", id="P4", master_id="M4", mean_ce=518, date="468-568 CE", assay="1240k", review="none", root=True, reserved=False),
                    dict(kind="person", id="P_graph_only", master_id="MG", mean_ce=520, date="470-570 CE", assay="1240k", review="none", root=True, reserved=False),
                ]),
                encoding="utf-8",
            )

            spec_all = root / "spec_all.json"
            spec_all.write_text(json.dumps({
                "cohort_schema": 1,
                "name": "All",
                "roles": [{"role": "focal"}],
            }), encoding="utf-8")

            # Strict mode fails closed when non-overlapping IDs are selected
            with self.assertRaises(ValueError):
                sc.main([
                    "both", "--bundle", str(bdir), "--panel", str(panel_p),
                    "--spec", str(spec_all), "--sync", "strict", "--out", str(root / "strict_out"),
                ])

            # Intersection mode writes both bundle & graph into one synchronized cohort directory
            out = root / "inter_out"
            rc = sc.main([
                "both", "--bundle", str(bdir), "--panel", str(panel_p),
                "--spec", str(spec_all), "--sync", "intersection", "--out", str(out),
            ])
            self.assertEqual(rc, 0)
            b_rows, _, _, _, _ = pg.load_packed_bundle(out, exclude_regions=False)
            g_panel = Panel.read(out / "panel.jsonl")
            self.assertEqual([r["genetic_id"] for r in b_rows], ["P1", "P2", "P3", "P4"])
            self.assertEqual(set(g_panel.people), {"P1", "P2", "P3", "P4"})

            # Fail closed on unknown key typo in spec
            bad_spec = root / "bad_spec.json"
            bad_spec.write_text(json.dumps({
                "cohort_schema": 1,
                "name": "Bad",
                "roles": [{"role": "focal", "where": {"panel_any": ["x"]}}],
            }), encoding="utf-8")
            with self.assertRaises(ValueError):
                sc.main(["bundle", "--bundle", str(bdir), "--spec", str(bad_spec), "--out", str(root / "bad_out")])

            # Fail closed on forward role reference in neighbors.seeds
            fwd_spec = root / "fwd_spec.json"
            fwd_spec.write_text(json.dumps({
                "cohort_schema": 1,
                "name": "ForwardRef",
                "roles": [
                    {"role": "bg", "neighbors": {"seeds": "role:focal", "k": 5}},
                    {"role": "focal"},
                ],
            }), encoding="utf-8")
            with self.assertRaises(ValueError):
                sc.main(["bundle", "--bundle", str(bdir), "--spec", str(fwd_spec), "--out", str(root / "fwd_out")])

    def test_per_seed_centroid_min_neighbors_and_date_overlap_and_exclude_reserved(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            ids = ["S1", "S2", "NearS1", "NearS2", "Mid", "Res"]
            panel_p = root / "panel.jsonl"
            panel_p.write_text(
                "".join(model_encode(r) + "\n" for r in [
                    dict(kind="panel", schema=1, name="Single", build="GRCh37", min_cm="4"),
                    dict(kind="person", id="S1", master_id="M1", mean_ce=500, date="450-550 CE", assay="1240k", review="none", root=True, reserved=False),
                    dict(kind="person", id="S2", master_id="M2", mean_ce=500, date="450-550 CE", assay="1240k", review="none", root=True, reserved=False),
                    dict(kind="person", id="NearS1", master_id="M3", mean_ce=500, date="450-550 CE", assay="1240k", review="none", root=True, reserved=False),
                    dict(kind="person", id="NearS2", master_id="M4", mean_ce=500, date="450-550 CE", assay="1240k", review="none", root=True, reserved=False),
                    dict(kind="person", id="Mid", master_id="M5", mean_ce=1500, date="1450-1550 CE", assay="1240k", review="none", root=True, reserved=False),
                    dict(kind="person", id="Res", master_id="M6", mean_ce=500, date="450-550 CE", assay="1240k", review="none", root=False, reserved=True),
                ]),
                encoding="utf-8",
            )
            dig = Panel.read(panel_p).digest
            ped_p = root / "ped.jsonl"
            ped_p.write_text(
                "".join(model_encode(r) + "\n" for r in [
                    dict(kind="birth", release=dig, person="S1", early=400, late=550, sex="M", source="C14"),
                    dict(kind="birth", release=dig, person="S2", early=400, late=550, sex="F", source="C14"),
                    dict(kind="birth", release=dig, person="NearS1", early=420, late=560, sex="M", source="C14"),
                    dict(kind="birth", release=dig, person="NearS2", early=420, late=560, sex="F", source="C14"),
                    dict(kind="birth", release=dig, person="Mid", early=1400, late=1550, sex="M", source="C14"),
                ]),
                encoding="utf-8",
            )
            emb = np.array([
                [-2.0, 0.0],  # S1
                [+2.0, 0.0],  # S2
                [-1.9, 0.0],  # NearS1 (closest to S1)
                [+1.9, 0.0],  # NearS2 (closest to S2)
                [0.0, 0.1],   # Mid (closest to centroid, but dated 1400-1550 CE!)
                [-1.95, 0.0], # Res (reserved!)
            ], dtype=np.float32)
            emb_p = root / "emb.npz"
            np.savez(emb_p, genetic_id=np.array(ids, dtype="U"), embedding=emb)

            # per_seed picks NearS1 for S1 and NearS2 for S2, while excluding Res and Mid (outside date_overlap)
            spec_p = root / "spec_ps.json"
            spec_p.write_text(json.dumps({
                "cohort_schema": 1,
                "name": "Per-seed dated cohort",
                "exclude": {"reserved": True},
                "roles": [
                    {"role": "focal", "where": {"ids": ["S1", "S2"]}},
                    {
                        "role": "background",
                        "where": {"date_overlap": [300, 700]},
                        "neighbors": {"seeds": "role:focal", "mode": "per_seed", "k": 1},
                    },
                ],
            }), encoding="utf-8")
            out_ps = root / "out_ps"
            self.assertEqual(sc.main([
                "graph", "--panel", str(panel_p), "--pedigrees", str(ped_p),
                "--embedding", str(emb_p), "--spec", str(spec_p), "--out", str(out_ps),
            ]), 0)
            p_ps = Panel.read(out_ps / "panel.jsonl")
            self.assertEqual(set(p_ps.people), {"S1", "S2", "NearS1", "NearS2"})

            # centroid mode without date filter picks Mid first (closest to (0, 0))
            spec_c = root / "spec_c.json"
            spec_c.write_text(json.dumps({
                "cohort_schema": 1,
                "name": "Centroid cohort",
                "exclude": {"reserved": True},
                "roles": [
                    {"role": "focal", "where": {"ids": ["S1", "S2"]}},
                    {"role": "background", "neighbors": {"seeds": "role:focal", "mode": "centroid", "k": 1}},
                ],
            }), encoding="utf-8")
            out_c = root / "out_c"
            self.assertEqual(sc.main([
                "graph", "--panel", str(panel_p), "--embedding", str(emb_p),
                "--spec", str(spec_c), "--out", str(out_c),
            ]), 0)
            p_c = Panel.read(out_c / "panel.jsonl")
            self.assertEqual(set(p_c.people), {"S1", "S2", "Mid"})

            # Standalone canonical-registry-v1 panel with source_networks supports panels_any without membership.tsv
            canon_p = root / "canon_merged.jsonl"
            canon_recs = [
                dict(kind="panel", schema=1, name="Canonical", build="GRCh37", min_cm="4", protocol="canonical-registry-v1"),
                dict(kind="person", id="C1", date="500 CE", mean_ce=500, assay="1240k", review="ok", root=True, reserved=False, source_networks=["steppe"]),
                dict(kind="person", id="C2", date="500 CE", mean_ce=500, assay="1240k", review="ok", root=True, reserved=False, source_networks=["levant"]),
            ]
            canon_p.write_text("".join(json.dumps(r) + "\n" for r in canon_recs), encoding="utf-8")
            spec_sn = root / "spec_sn.json"
            spec_sn.write_text(json.dumps({
                "cohort_schema": 1,
                "name": "Canonical source_networks filter",
                "roles": [{"role": "focal", "where": {"panels_any": ["steppe"]}}],
            }), encoding="utf-8")
            out_sn = root / "out_sn"
            self.assertEqual(sc.main(["graph", "--panel", str(canon_p), "--spec", str(spec_sn), "--out", str(out_sn)]), 0)
            p_sn = Panel.read(out_sn / "panel.jsonl")
            self.assertEqual(set(p_sn.people), {"C1"})
            self.assertEqual(p_sn.people["C1"]["source_networks"], ["steppe"])

    def test_singletons_family_quotient_graph_neighbors_and_complements(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            # Graph topology:
            #   Links chain: F1 -- F2 -- F3 -- H2  (and hold on (F1, H2))
            #   Pedigree-only recorded arm: P1 -- P2
            #   True singletons: S1, S2, H1
            #   Reserved: R1
            panel_recs = [
                dict(kind="panel", schema=1, name="Topo", build="GRCh37", min_cm="4"),
                dict(kind="person", id="F1", date="500 CE", mean_ce=500, assay="1240k", review="ok", root=True, reserved=False, site="SiteA"),
                dict(kind="person", id="F2", date="500 CE", mean_ce=500, assay="1240k", review="ok", root=True, reserved=False, site="SiteA"),
                dict(kind="person", id="F3", date="500 CE", mean_ce=500, assay="1240k", review="ok", root=True, reserved=False, site="SiteA"),
                dict(kind="person", id="H2", date="500 CE", mean_ce=500, assay="1240k", review="ok", root=True, reserved=False, site="SiteA"),
                dict(kind="person", id="P1", date="500 CE", mean_ce=500, assay="1240k", review="ok", root=True, reserved=False, site="SiteB"),
                dict(kind="person", id="P2", date="500 CE", mean_ce=500, assay="1240k", review="ok", root=True, reserved=False, site="SiteB"),
                dict(kind="person", id="S1", date="500 CE", mean_ce=500, assay="1240k", review="ok", root=True, reserved=False, site="SiteC"),
                dict(kind="person", id="S2", date="500 CE", mean_ce=500, assay="1240k", review="ok", root=True, reserved=False, site="SiteC"),
                dict(kind="person", id="H1", date="500 CE", mean_ce=500, assay="1240k", review="ok", root=True, reserved=False, site="SiteC"),
                dict(kind="person", id="R1", date="500 CE", mean_ce=500, assay="1240k", review="ok", root=False, reserved=True, site="SiteC"),
                dict(kind="link", a="F1", b="F2", span=[1, 100, 200, "0", "15"], ref="l1", network="p1", map_id="m1"),
                dict(kind="link", a="F2", b="F3", span=[1, 100, 200, "0", "15"], ref="l2", network="p1", map_id="m1"),
                dict(kind="link", a="F3", b="H2", span=[1, 100, 200, "0", "15"], ref="l3", network="p1", map_id="m1"),
            ]
            panel_p = root / "panel.jsonl"
            panel_p.write_text("".join(json.dumps(r) + "\n" for r in panel_recs), encoding="utf-8")
            dig = Panel.read(panel_p).digest

            ped_recs = [
                dict(kind="arm", release=dig, a="P1", b="P2", evidence="recorded",
                     markers=None, detection=None, copy="unknown", parent="unknown", source="lit"),
                dict(kind="arm", release=dig, a="F1", b="H2", evidence="hold",
                     markers=None, detection=None, copy="unknown", parent="unknown", source="dup"),
            ]
            ped_p = root / "pedigrees.jsonl"
            ped_p.write_text("".join(json.dumps(r) + "\n" for r in ped_recs), encoding="utf-8")

            meta_p = root / "meta.tsv"
            meta_p.write_text(
                "genetic_id\tn_called\n"
                "F1\t100\nF2\t500\nF3\t200\nH2\t50\n"
                "P1\t300\nP2\t400\nS1\t250\nS2\t150\nH1\t100\nR1\t999\n",
                encoding="utf-8",
            )

            # 1a. singletons_only (zero measured links) vs family_singletons_only (zero links & zero family arms)
            spec_ls = root / "link_singletons.json"
            spec_ls.write_text(json.dumps({
                "cohort_schema": 1, "name": "Link singletons",
                "exclude": {"reserved": True},
                "roles": [{"role": "singletons", "where": {"singletons_only": True}}],
            }), encoding="utf-8")
            out_ls = root / "out_ls"
            self.assertEqual(sc.main([
                "graph", "--panel", str(panel_p), "--pedigrees", str(ped_p),
                "--spec", str(spec_ls), "--out", str(out_ls),
            ]), 0)
            self.assertEqual(set(Panel.read(out_ls / "panel.jsonl").people), {"P1", "P2", "S1", "S2", "H1"})

            spec_fs = root / "fam_singletons.json"
            spec_fs.write_text(json.dumps({
                "cohort_schema": 1, "name": "Family singletons",
                "exclude": {"reserved": True},
                "roles": [{"role": "singletons", "where": {"family_singletons_only": True}}],
            }), encoding="utf-8")
            out_fs = root / "out_fs"
            self.assertEqual(sc.main([
                "graph", "--panel", str(panel_p), "--pedigrees", str(ped_p),
                "--spec", str(spec_fs), "--out", str(out_fs),
            ]), 0)
            self.assertEqual(set(Panel.read(out_fs / "panel.jsonl").people), {"S1", "S2", "H1"})

            # 1b. 1-per-family quotient via cap on family_component_id ordered by n_called
            spec_q = root / "quotient.json"
            spec_q.write_text(json.dumps({
                "cohort_schema": 1, "name": "Family quotient",
                "exclude": {"reserved": True},
                "roles": [{
                    "role": "unrelated",
                    "cap": {"group_col": "family_component_id", "max_per_group": 1, "order_by": "n_called", "descending": True},
                }],
            }), encoding="utf-8")
            out_q = root / "out_q"
            self.assertEqual(sc.main([
                "graph", "--panel", str(panel_p), "--pedigrees", str(ped_p), "--metadata", str(meta_p),
                "--spec", str(spec_q), "--out", str(out_q),
            ]), 0)
            self.assertEqual(set(Panel.read(out_q / "panel.jsonl").people), {"F2", "P2", "S1", "S2", "H1"})

            # 2. graph_neighbors: 1-hop vs full component closure (respecting holds) vs family edges
            spec_h1 = root / "hops1.json"
            spec_h1.write_text(json.dumps({
                "cohort_schema": 1, "name": "1-hop links",
                "exclude": {"reserved": True},
                "roles": [
                    {"role": "focal", "where": {"ids": ["F1"]}},
                    {"role": "near", "graph_neighbors": {"seeds": "role:focal", "edges": "links", "hops": 1}},
                ],
            }), encoding="utf-8")
            out_h1 = root / "out_h1"
            self.assertEqual(sc.main([
                "graph", "--panel", str(panel_p), "--pedigrees", str(ped_p),
                "--spec", str(spec_h1), "--out", str(out_h1),
            ]), 0)
            self.assertEqual(set(Panel.read(out_h1 / "panel.jsonl").people), {"F1", "F2"})

            spec_cc = root / "closure.json"
            spec_cc.write_text(json.dumps({
                "cohort_schema": 1, "name": "Full link component minus held",
                "exclude": {"reserved": True},
                "roles": [
                    {"role": "focal", "where": {"ids": ["F1"]}},
                    {"role": "cluster", "graph_neighbors": {"seeds": "role:focal", "edges": "links", "hops": None}},
                ],
            }), encoding="utf-8")
            out_cc = root / "out_cc"
            self.assertEqual(sc.main([
                "graph", "--panel", str(panel_p), "--pedigrees", str(ped_p),
                "--spec", str(spec_cc), "--out", str(out_cc),
            ]), 0)
            # H2 is reachable via F1-F2-F3-H2 but held against seed F1 -> excluded!
            self.assertEqual(set(Panel.read(out_cc / "panel.jsonl").people), {"F1", "F2", "F3"})

            spec_fam = root / "fam_closure.json"
            spec_fam.write_text(json.dumps({
                "cohort_schema": 1, "name": "Family arm closure",
                "exclude": {"reserved": True},
                "roles": [
                    {"role": "cluster", "graph_neighbors": {"seeds": ["P1"], "edges": "family", "hops": None}},
                ],
            }), encoding="utf-8")
            out_fam = root / "out_fam"
            self.assertEqual(sc.main([
                "graph", "--panel", str(panel_p), "--pedigrees", str(ped_p),
                "--spec", str(spec_fam), "--out", str(out_fam),
            ]), 0)
            self.assertEqual(set(Panel.read(out_fam / "panel.jsonl").people), {"P1", "P2"})

            # 3a. Direct --complement respects exclude.reserved and writes reproducible complement:true spec
            spec_base = root / "linked_base.json"
            spec_base.write_text(json.dumps({
                "cohort_schema": 1, "name": "Linked cluster",
                "exclude": {"reserved": True},
                "roles": [{"role": "linked", "where": {"ranges": {"link_component_size": [2, None]}}}],
            }), encoding="utf-8")
            out_comp = root / "out_comp"
            self.assertEqual(sc.main([
                "graph", "--panel", str(panel_p), "--pedigrees", str(ped_p),
                "--spec", str(spec_base), "--complement", "--out", str(out_comp),
            ]), 0)
            self.assertEqual(set(Panel.read(out_comp / "panel.jsonl").people), {"P1", "P2", "S1", "S2", "H1"})
            self.assertTrue(json.loads((out_comp / "cohort_spec.json").read_text(encoding="utf-8"))["complement"])
            # Re-running the saved cohort_spec.json without --complement reproduces the complement identically!
            out_comp_re = root / "out_comp_re"
            self.assertEqual(sc.main([
                "graph", "--panel", str(panel_p), "--pedigrees", str(ped_p),
                "--spec", str(out_comp / "cohort_spec.json"), "--out", str(out_comp_re),
            ]), 0)
            self.assertEqual(
                set(Panel.read(out_comp_re / "panel.jsonl").people),
                set(Panel.read(out_comp / "panel.jsonl").people),
            )

            # 3b. Scoped complement via exclude.cohorts (dir + jsonl), exclude.specs, and where.not
            spec_ec = root / "ex_cohort.json"
            spec_ec.write_text(json.dumps({
                "cohort_schema": 1, "name": "SiteB+C minus fam_singletons",
                "exclude": {"reserved": True, "cohorts": [str(out_fs)]},
                "roles": [{"role": "rest", "where": {"not": {"columns_in": {"site": ["SiteA"]}}}}],
            }), encoding="utf-8")
            out_ec = root / "out_ec"
            self.assertEqual(sc.main([
                "graph", "--panel", str(panel_p), "--pedigrees", str(ped_p),
                "--spec", str(spec_ec), "--out", str(out_ec),
            ]), 0)
            self.assertEqual(set(Panel.read(out_ec / "panel.jsonl").people), {"P1", "P2"})
            mf_ec = sc._read_tsv(out_ec / "cohort_manifest.tsv")[1]
            self.assertTrue(any(r["kind"] == "exclude_cohort" and r["count"] == "3" for r in mf_ec))

            spec_es = root / "ex_spec.json"
            spec_es.write_text(json.dumps({
                "cohort_schema": 1, "name": "All minus linked_base spec",
                "exclude": {"reserved": True, "specs": [str(spec_base)]},
                "roles": [{"role": "complement", "where": {"not": {"ids": ["H1"]}}}],
            }), encoding="utf-8")
            out_es = root / "out_es"
            self.assertEqual(sc.main([
                "graph", "--panel", str(panel_p), "--pedigrees", str(ped_p),
                "--spec", str(spec_es), "--out", str(out_es),
            ]), 0)
            self.assertEqual(set(Panel.read(out_es / "panel.jsonl").people), {"P1", "P2", "S1", "S2"})
            mf_es = sc._read_tsv(out_es / "cohort_manifest.tsv")[1]
            self.assertTrue(any(r["kind"] == "exclude_spec" and r["count"] == "4" for r in mf_es))

            # Cyclic exclude.specs fails closed
            cyc_a, cyc_b = root / "cyc_a.json", root / "cyc_b.json"
            cyc_a.write_text(json.dumps({"cohort_schema": 1, "name": "A", "exclude": {"specs": [str(cyc_b)]}, "roles": [{"role": "r"}]}), encoding="utf-8")
            cyc_b.write_text(json.dumps({"cohort_schema": 1, "name": "B", "exclude": {"specs": [str(cyc_a)]}, "roles": [{"role": "r"}]}), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "Cyclic exclude.specs"):
                sc.main(["graph", "--panel", str(panel_p), "--spec", str(cyc_a), "--out", str(root / "out_cyc")])

            # 4. Bundle mode: fail-closed without graph, succeeds with optional --panel (writing bundle only)
            b_rows = [dict(genetic_id=pid, master_id=pid, role="PRIMARY") for pid in ("F1", "F2", "F3", "H2", "P1", "P2", "S1", "S2", "H1")]
            bundle_dir = _make_synthetic_bundle(root / "topo_bundle", b_rows, np.zeros((len(b_rows), 16), dtype=np.uint8))
            with self.assertRaisesRegex(ValueError, "requires a graph"):
                sc.main(["bundle", "--bundle", str(bundle_dir), "--spec", str(spec_q), "--out", str(root / "out_fail_b")])
            out_bq = root / "out_bq"
            self.assertEqual(sc.main([
                "bundle", "--bundle", str(bundle_dir), "--panel", str(panel_p), "--pedigrees", str(ped_p),
                "--metadata", str(meta_p), "--spec", str(spec_q), "--out", str(out_bq),
            ]), 0)
            self.assertFalse((out_bq / "panel.jsonl").exists())
            self.assertEqual({r["genetic_id"] for r in sc._read_tsv(out_bq / "panel.tsv")[1]}, {"F2", "P2", "S1", "S2", "H1"})

    def test_same_as_different_from_partition_matching_and_map_id_resolution(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            # Multi-map canonical-registry-v1 panel testing:
            #   - comma-containing scalar site strings ("Erfurt, Germany" vs "Tarrega, Spain")
            #   - auto-resolved map_id from header["maps"] + root_in (even for unlinked people!)
            #   - same_as + different_from combined (same country, different site)
            #   - multi-column tuple cols: ["country", "period"]
            #   - multi-token column col: "panels" and col: "map_ids"
            #   - allow_missing=False (default) vs allow_missing=True on different_from
            #   - fail-closed on typo/empty seed values and forward role references
            panel_recs = [
                dict(
                    kind="panel", schema=1, name="PartitionTest", build="GRCh37", min_cm="4",
                    protocol="canonical-registry-v1",
                    maps={"med_a": "grch37_1240k_std", "med_b": "grch37_1240k_std", "pac": "grch37_pacific_offset", "jewish": "grch37_jewish_imputed"},
                ),
                dict(kind="person", id="A1", date="500 CE", mean_ce=500, assay="1240k", review="ok", root=True, reserved=False,
                     site="Erfurt, Germany", country="Germany", period="Medieval", source_networks=["med_a"], root_in=["med_a"]),
                dict(kind="person", id="A2", date="500 CE", mean_ce=500, assay="1240k", review="ok", root=True, reserved=False,
                     site="Erfurt, Germany", country="Germany", period="Medieval", source_networks=["med_b"], root_in=["med_b"]),
                dict(kind="person", id="A3", date="500 CE", mean_ce=500, assay="1240k", review="ok", root=True, reserved=False,
                     site="Mainz, Germany", country="Germany", period="Medieval", source_networks=["med_a"], root_in=["med_a"]),
                dict(kind="person", id="A4", date="500 CE", mean_ce=500, assay="1240k", review="ok", root=True, reserved=False,
                     site="Mainz, Germany", country="Germany", period="Roman", source_networks=["med_a"], root_in=["med_a"]),
                dict(kind="person", id="B1", date="500 CE", mean_ce=500, assay="1240k", review="ok", root=True, reserved=False,
                     site="Tarrega, Spain", country="Spain", period="Medieval", source_networks=["jewish", "med_b"], root_in=["med_b"]),
                dict(kind="person", id="P1", date="500 CE", mean_ce=500, assay="1240k", review="ok", root=True, reserved=False,
                     site="Guam", country="Guam", period="Medieval", source_networks=["pac"], root_in=["pac"]),
                dict(kind="person", id="U1", date="500 CE", mean_ce=500, assay="1240k", review="ok", root=True, reserved=False,
                     site="", country="Germany", period="Medieval", source_networks=["med_a"], root_in=["med_a"]),
            ]
            panel_p = root / "panel.jsonl"
            panel_p.write_text("".join(json.dumps(r) + "\n" for r in panel_recs), encoding="utf-8")

            # 1. same_as on scalar site (preserving commas) + same_as on auto-resolved map_id
            spec_site = root / "same_site.json"
            spec_site.write_text(json.dumps({
                "cohort_schema": 1, "name": "Same site closure",
                "roles": [
                    {"role": "focal", "where": {"ids": ["A1"]}},
                    {"role": "site_mates", "same_as": {"seeds": "role:focal", "col": "site"}},
                ],
            }), encoding="utf-8")
            out_site = root / "out_site"
            self.assertEqual(sc.main(["graph", "--panel", str(panel_p), "--spec", str(spec_site), "--out", str(out_site)]), 0)
            self.assertEqual(set(Panel.read(out_site / "panel.jsonl").people), {"A1", "A2"})

            # 2. same_as on map_id pulls in all grch37_1240k_std profiles (incl. B1 via root_in=["med_b"]), excludes Guam (pac)
            spec_map = root / "same_map.json"
            spec_map.write_text(json.dumps({
                "cohort_schema": 1, "name": "Same map_id",
                "roles": [
                    {"role": "focal", "where": {"ids": ["A1"]}},
                    {"role": "same_map", "same_as": {"seeds": "role:focal", "col": "map_id"}},
                ],
            }), encoding="utf-8")
            out_map = root / "out_map"
            self.assertEqual(sc.main(["graph", "--panel", str(panel_p), "--spec", str(spec_map), "--out", str(out_map)]), 0)
            self.assertEqual(set(Panel.read(out_map / "panel.jsonl").people), {"A1", "A2", "A3", "A4", "B1", "U1"})

            # 3. Same country, strictly different site (default allow_missing=False excludes U1 with blank site)
            spec_cs = root / "same_country_diff_site.json"
            spec_cs.write_text(json.dumps({
                "cohort_schema": 1, "name": "Same country different site",
                "roles": [
                    {"role": "focal", "where": {"ids": ["A1"]}},
                    {
                        "role": "cross_site",
                        "same_as": {"seeds": "role:focal", "col": "country"},
                        "different_from": {"seeds": "role:focal", "col": "site"},
                    },
                ],
            }), encoding="utf-8")
            out_cs = root / "out_cs"
            self.assertEqual(sc.main(["graph", "--panel", str(panel_p), "--spec", str(spec_cs), "--out", str(out_cs)]), 0)
            self.assertEqual(set(Panel.read(out_cs / "panel.jsonl").people), {"A1", "A3", "A4"})

            # With allow_missing=True on different_from, U1 (blank site, Germany) is included too
            spec_cs_m = root / "same_country_diff_site_missing.json"
            spec_cs_m.write_text(json.dumps({
                "cohort_schema": 1, "name": "Same country different site allow_missing",
                "roles": [
                    {"role": "focal", "where": {"ids": ["A1"]}},
                    {
                        "role": "cross_site",
                        "same_as": {"seeds": "role:focal", "col": "country"},
                        "different_from": {"seeds": "role:focal", "col": "site", "allow_missing": True},
                    },
                ],
            }), encoding="utf-8")
            out_cs_m = root / "out_cs_m"
            self.assertEqual(sc.main(["graph", "--panel", str(panel_p), "--spec", str(spec_cs_m), "--out", str(out_cs_m)]), 0)
            self.assertEqual(set(Panel.read(out_cs_m / "panel.jsonl").people), {"A1", "A3", "A4", "U1"})

            # 4. Multi-column tuple cols: ["country", "period"] excludes A4 (Germany, Roman)
            spec_tup = root / "same_tuple.json"
            spec_tup.write_text(json.dumps({
                "cohort_schema": 1, "name": "Same country+period",
                "roles": [
                    {"role": "focal", "where": {"ids": ["A1"]}},
                    {"role": "peers", "same_as": {"seeds": "role:focal", "cols": ["country", "period"]}},
                ],
            }), encoding="utf-8")
            out_tup = root / "out_tup"
            self.assertEqual(sc.main(["graph", "--panel", str(panel_p), "--spec", str(spec_tup), "--out", str(out_tup)]), 0)
            self.assertEqual(set(Panel.read(out_tup / "panel.jsonl").people), {"A1", "A2", "A3", "U1"})

            # 5. Multi-token column col: "panels" matches any shared panel (B1 has jewish + med_b -> matches A2 on med_b)
            spec_pan = root / "same_panels.json"
            spec_pan.write_text(json.dumps({
                "cohort_schema": 1, "name": "Shared panel token",
                "roles": [
                    {"role": "focal", "where": {"ids": ["B1"]}},
                    {"role": "mates", "same_as": {"seeds": "role:focal", "col": "panels"}},
                ],
            }), encoding="utf-8")
            out_pan = root / "out_pan"
            self.assertEqual(sc.main(["graph", "--panel", str(panel_p), "--spec", str(spec_pan), "--out", str(out_pan)]), 0)
            self.assertEqual(set(Panel.read(out_pan / "panel.jsonl").people), {"B1", "A2"})

            # 6. Fail-closed on typo'd column (zero seeds have value) and forward role reference
            spec_bad_col = root / "bad_col.json"
            spec_bad_col.write_text(json.dumps({
                "cohort_schema": 1, "name": "Bad col",
                "roles": [
                    {"role": "focal", "where": {"ids": ["A1"]}},
                    {"role": "x", "same_as": {"seeds": "role:focal", "col": "SiteTypo"}},
                ],
            }), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "zero seeds have a non-missing value"):
                sc.main(["graph", "--panel", str(panel_p), "--spec", str(spec_bad_col), "--out", str(root / "out_bad_col")])

            spec_fwd = root / "bad_fwd.json"
            spec_fwd.write_text(json.dumps({
                "cohort_schema": 1, "name": "Forward ref",
                "roles": [
                    {"role": "a", "same_as": {"seeds": "role:b", "col": "site"}},
                    {"role": "b", "where": {"ids": ["A1"]}},
                ],
            }), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "unknown or later role"):
                sc.main(["graph", "--panel", str(panel_p), "--spec", str(spec_fwd), "--out", str(root / "out_fwd")])


if __name__ == "__main__":
    unittest.main()

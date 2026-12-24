"""An opt-in projection leaves source evidence unchanged."""
from copy import deepcopy
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from genetic_network.lineages import report
from genetic_network.lineages.evidence import Evidence
from genetic_network.lineages.projection import projection_header
from genetic_network.model import Panel, encode
from tests.test_lineages import by_target, call, fixture, header, table, tree


class ProjectionTests(unittest.TestCase):
    def setUp(self):
        self.panel = Panel(fixture())
        self.calls = [header(self.panel)] + [
            call(person, branch, tree="original", version="3", support="reported")
            for person, branch in (("D","G"), ("E","G1"), ("A","K"))]
        base = Evidence(self.panel, self.calls)
        self.keys = {v["person"]: k for k, v in base.observations.items()}
        self.projection = [projection_header(self.panel, base), tree(aliases={}),
            dict(kind="project", system="Y", tree="synthetic", version="1",
                 observations={k:r["branch"] for k,r in base.observations.items()})]

    def search(self, person="D", **kwargs):
        return report(self.panel, self.calls, start=person, projection=self.projection, **kwargs)

    def test_direct_only(self):
        original = deepcopy(self.calls)
        result = self.search()
        self.assertEqual(by_target(result)["E"]["state"], "ancestor")
        self.assertEqual(by_target(result)["A"]["state"], "ancestor")
        self.assertEqual(table(result,"groups")[0]["tree"], "synthetic")
        self.assertEqual(by_target(self.search("E"))["D"]["state"], "descendant")
        self.assertEqual(by_target(self.search("E"))["A"]["finding"], "unresolved")
        self.assertEqual(table(self.search(labels_only=True),"groups"), [])
        self.assertEqual({r["tree"] for r in table(result,"observations")}, {"original"})
        self.assertEqual(self.calls, original)
        self.projection[1:] = self.projection[1:][::-1]
        self.assertEqual(result, self.search())
        self.assertNotIn(self.keys["E"], {r["key"] for r in
            table(self.search(hide=[("D","E")]),"projection")})

    def test_missing_crosswalk_falls_back(self):
        del self.projection[2]["observations"][self.keys["E"]]
        self.assertEqual(by_target(self.search())["E"]["state"], "different_label")
        self.assertEqual(by_target(self.search())["A"]["state"], "ancestor")

    def test_stale_unreviewed_duplicate_and_alias(self):
        saved = deepcopy(self.projection)
        for mutate in (lambda h,t,m: h.update(release="bad"),
                       lambda h,t,m: h.update(observations_sha256="bad"),
                       lambda h,t,m: m["observations"].update({self.keys["D"]:"K"}),
                       lambda h,t,m: t.update(aliases={"legacy":"G"}),
                       lambda h,t,m: t["parents"].update(G="K"),
                       lambda h,t,m: m.update(system="mt"),
                       lambda h,t,m: self.projection.append(m)):
            self.projection = deepcopy(saved)
            mutate(*self.projection)
            with self.assertRaises(ValueError):
                self.search()

    def test_no_override_of_flags_support_or_different_versions(self):
        for changed in (dict(flags=["caution"]), dict(support="supported"),
                        dict(method="markers"), dict(version="other")):
            calls = deepcopy(self.calls)
            calls[1].update(changed)
            self.projection[0] = projection_header(self.panel, Evidence(self.panel, calls))
            with self.assertRaises(ValueError):
                report(self.panel, calls, start="D", projection=self.projection)

    def test_cli_and_no_default_output_change(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            for name, rows in (("p",fixture()), ("c",self.calls), ("x",self.projection)):
                (root / name).write_text("".join(encode(r)+"\n" for r in rows))
            for name, args in (("old", []), ("new", ["--projection",str(root/"x")])):
                subprocess.run([sys.executable, "-B", "-m", "genetic_network.lineages",
                                root/"p", root/"c", "--start", "D", "--out", root/name, *args],
                               check=True, stdout=subprocess.PIPE)
            self.assertFalse((root/"old/projection.tsv").exists())
            self.assertIn("synthetic", (root/"new/projection.tsv").read_text())
            self.assertEqual((root/"old/observations.tsv").read_bytes(), (root/"new/observations.tsv").read_bytes())

    def test_declared_multi_origin_and_marker_projection(self):
        calls = [
            header(self.panel),
            call("D", "G", system="mt", tree=None, version=None, method="archive", support="reported"),
            call("E", "G1", system="mt", tree="PhyloTree", version="17.3", method="markers",
                 support="supported", id="Emt_bam"),
            call("A", "K", system="mt", tree="PhyloTree", version="17.3", method="markers",
                 support="supported", id="Amt_bam"),
            call("B", "G1", system="mt", tree="PhyloTree", version="17.3", method="markers",
                 support="reported", id="Bmt_bam"),
        ]
        base = Evidence(self.panel, calls)
        origins = [
            dict(method="archive", support="reported", tree=None, version=None),
            dict(method="markers", support="supported", tree="PhyloTree", version="17.3"),
            dict(method="markers", support="reported", tree="PhyloTree", version="17.3"),
        ]
        proj = [
            projection_header(self.panel, base),
            tree("mt", tree="PhyloTree RSRS", version="17.2", aliases={}),
            dict(kind="project", system="mt", tree="PhyloTree RSRS", version="17.2",
                 origins=origins,
                 observations={k: r["branch"] for k, r in base.observations.items()}),
        ]
        # Archive reported D (G) vs marker supported E (G1) and A (K)
        res_d = report(self.panel, calls, start="D", system="mt", projection=proj)
        hits_d = by_target(res_d)
        self.assertEqual(hits_d["E"]["state"], "ancestor")
        self.assertEqual(hits_d["E"]["finding"], "compatible")
        self.assertEqual(hits_d["B"]["state"], "ancestor")
        self.assertEqual(hits_d["A"]["state"], "ancestor")
        # Supported E (G1) vs supported A (K) calls conflict; vs reported D (G) is descendant;
        # vs reported B (G1) is same_branch.
        res_e = report(self.panel, calls, start="E", system="mt", projection=proj)
        hits_e = by_target(res_e)
        self.assertEqual(hits_e["A"]["state"], "conflict")
        self.assertEqual(hits_e["A"]["finding"], "conflict")
        self.assertEqual(hits_e["A"]["shared"], "G")
        self.assertEqual(hits_e["D"]["state"], "descendant")
        self.assertEqual(hits_e["B"]["state"], "same_branch")
        # Supported A (K) vs reported B (G1) stays conservatively unresolved (not conflict)
        res_a = report(self.panel, calls, start="A", system="mt", projection=proj)
        self.assertEqual(by_target(res_a)["B"]["state"], "unresolved")
        # Original observations retain real method/tree/version
        obs = {r["person"]: r for r in table(res_d, "observations")}
        self.assertEqual((obs["E"]["method"], obs["E"]["tree"], obs["E"]["version"]),
                         ("markers", "PhyloTree", "17.3"))
        self.assertEqual((obs["D"]["method"], obs["D"]["tree"], obs["D"]["version"]),
                         ("archive", None, None))
        # Reject undeclared, unused, duplicate, uncertain, flagged, or target-colliding origins
        for mutate in (
            lambda p: p[2]["origins"].pop(),
            lambda p: p[2]["origins"].append(dict(method="archive", support="reported", tree="other", version="1")),
            lambda p: p[2]["origins"].append(dict(p[2]["origins"][0])),
            lambda p: p[2]["origins"].__setitem__(0, dict(method="archive", support="uncertain", tree=None, version=None)),
            lambda p: p[2].update(origins=[]),
            lambda p: p[2]["origins"].__setitem__(1, dict(method="markers", support="supported", tree="PhyloTree RSRS", version="17.2")),
        ):
            bad = deepcopy(proj)
            mutate(bad)
            with self.assertRaises(ValueError):
                report(self.panel, calls, start="D", system="mt", projection=bad)
        # Flagged observation stays rejected even when origin is declared
        flagged_calls = deepcopy(calls)
        flagged_calls[2]["flags"] = ["low_quality"]
        flagged_proj = deepcopy(proj)
        flagged_proj[0] = projection_header(self.panel, Evidence(self.panel, flagged_calls))
        with self.assertRaises(ValueError):
            report(self.panel, flagged_calls, start="D", system="mt", projection=flagged_proj)

    def test_audited_crosswalk_preserves_raw_labels_and_reconciles_replicates(self):
        # Poseidon ISOGG & clade-prefixed archive calls vs AADR YFull-style calls + BAM replicate
        calls = [
            header(self.panel),
            call("D", "I1-G1", system="Y", tree=None, version=None, method="archive", support="reported", id="D_pos"),
            call("E", "G1", system="Y", tree=None, version=None, method="archive", support="reported", id="E_aadr"),
            call("A", "R1a1a~", system="Y", tree=None, version=None, method="archive", support="reported", id="A_pos"),
            # B has BOTH a Poseidon archive call (crosswalked to G1) and a BAM markers call (exact G1)
            call("B", "I1-G1", system="Y", tree=None, version=None, method="archive", support="reported", id="B_pos"),
            call("B", "G1", system="Y", tree="YFull", version="12.03-bam", method="markers", support="supported", id="B_bam"),
        ]
        base = Evidence(self.panel, calls)
        by_id = {r["id"]: k for k, r in base.observations.items()}
        cw_sha = "b" * 64
        proj = [
            projection_header(self.panel, base),
            tree("Y", tree="YFull", version="12.03", aliases={}),
            dict(
                kind="project", system="Y", tree="YFull", version="12.03",
                origins=[
                    dict(method="archive", support="reported", tree=None, version=None),
                    dict(method="markers", support="supported", tree="YFull", version="12.03-bam"),
                ],
                observations={by_id["E_aadr"]: "G1", by_id["B_bam"]: "G1"},
                crosswalk={by_id["D_pos"]: "G1", by_id["A_pos"]: "G", by_id["B_pos"]: "G1"},
                crosswalk_source="poseidon_yfull_crosswalk.tsv",
                crosswalk_sha256=cw_sha,
            ),
        ]
        res = report(self.panel, calls, start="D", system="Y", projection=proj)
        hits = by_target(res)
        # D (I1-G1 -> G1) vs E (G1 -> G1): exact same_branch, raw labels preserved, same_label=0
        self.assertEqual(hits["E"]["state"], "same_branch")
        self.assertEqual(hits["E"]["finding"], "compatible")
        self.assertEqual(hits["E"]["shared"], "G1")
        self.assertEqual(hits["E"]["branch_a"], "I1-G1")
        self.assertEqual(hits["E"]["branch_b"], "G1")
        self.assertEqual(hits["E"]["same_label"], 0)
        # D (I1-G1 -> G1) vs A (R1a1a~ -> G): descendant match on YFull 12.03
        self.assertEqual(hits["A"]["state"], "descendant")
        self.assertEqual(hits["A"]["finding"], "compatible")
        self.assertEqual(hits["A"]["shared"], "G")
        self.assertEqual(hits["A"]["branch_b"], "R1a1a~")
        # B's Poseidon archive + BAM markers replicates reconcile cleanly (NOT review!)
        self.assertEqual(hits["B"]["finding"], "compatible")
        self.assertEqual(hits["B"]["state"], "same_branch")

        # Raw observations.tsv keeps untouched published strings
        obs = {r["id"]: r for r in table(res, "observations")}
        self.assertEqual(obs["D_pos"]["branch"], "I1-G1")
        self.assertEqual(obs["A_pos"]["branch"], "R1a1a~")

        # projection.tsv exposes both raw branch, projected_branch, and mapped_via
        ptab = {r["key"]: r for r in table(res, "projection")}
        self.assertEqual(ptab[by_id["D_pos"]]["branch"], "I1-G1")
        self.assertEqual(ptab[by_id["D_pos"]]["projected_branch"], "G1")
        self.assertEqual(ptab[by_id["D_pos"]]["mapped_via"], "crosswalk")
        self.assertEqual(ptab[by_id["E_aadr"]]["mapped_via"], "exact")

        # references.tsv records crosswalk provenance
        refs = [r for r in table(res, "references") if r["kind"] == "crosswalk"]
        self.assertEqual(len(refs), 1)
        self.assertEqual(refs[0]["source"], "poseidon_yfull_crosswalk.tsv")
        self.assertEqual(refs[0]["source_sha256"], cw_sha)

        # --labels-only ignores the crosswalk and stays strictly literal (D matches B on literal "I1-G1", not E)
        res_lit = report(self.panel, calls, start="D", system="Y", projection=proj, labels_only=True)
        self.assertEqual(by_target(res_lit)["E"]["state"], "different_label")
        self.assertEqual(by_target(res_lit)["E"]["finding"], "different_label")
        self.assertEqual(by_target(res_lit)["B"]["finding"], "review")

        # Crosswalk-only project row (observations={}) is valid
        cw_only_calls = [header(self.panel), calls[1], calls[3]]
        cw_only_base = Evidence(self.panel, cw_only_calls)
        cw_only_ids = {r["id"]: k for k, r in cw_only_base.observations.items()}
        cw_only_proj = [
            projection_header(self.panel, cw_only_base),
            tree("Y", tree="YFull", version="12.03", aliases={}),
            dict(
                kind="project", system="Y", tree="YFull", version="12.03",
                observations={},
                crosswalk={cw_only_ids["D_pos"]: "G1", cw_only_ids["A_pos"]: "G"},
                crosswalk_source="poseidon_only.tsv",
                crosswalk_sha256=cw_sha,
            ),
        ]
        res_cw_only = report(self.panel, cw_only_calls, start="D", system="Y", projection=cw_only_proj)
        self.assertEqual(by_target(res_cw_only)["A"]["state"], "descendant")

        # Strict validation failures on malformed crosswalks
        for mutate in (
            lambda p: p[2].pop("crosswalk_source"),
            lambda p: p[2].pop("crosswalk_sha256"),
            lambda p: p[2].update(crosswalk_sha256="not-hex"),
            lambda p: p[2].update(crosswalk={}),
            lambda p: p[2]["crosswalk"].update({by_id["E_aadr"]: "G1"}),  # duplicate + identical branch
            lambda p: p[2]["crosswalk"].update({by_id["D_pos"]: "I1-G1"}),  # identical to raw branch
            lambda p: p[2]["crosswalk"].update({by_id["D_pos"]: "UNKNOWN_NODE"}),  # missing from tree
        ):
            bad = deepcopy(proj)
            mutate(bad)
            with self.assertRaises(ValueError):
                report(self.panel, calls, start="D", system="Y", projection=bad)

        # Flagged or uncertain observation cannot enter crosswalk
        for bad_update in (dict(flags=["provisional"]), dict(support="uncertain"), dict(branch=None, support="uncertain")):
            bad_calls = deepcopy(calls)
            bad_calls[1].update(bad_update)
            bad_base = Evidence(self.panel, bad_calls)
            bad_ids = {r["id"]: k for k, r in bad_base.observations.items()}
            bad_proj = deepcopy(proj)
            bad_proj[0] = projection_header(self.panel, bad_base)
            bad_proj[2]["observations"] = {bad_ids["E_aadr"]: "G1", bad_ids["B_bam"]: "G1"}
            bad_proj[2]["crosswalk"] = {bad_ids["D_pos"]: "G1", bad_ids["A_pos"]: "G", bad_ids["B_pos"]: "G1"}
            with self.assertRaises(ValueError):
                report(self.panel, bad_calls, start="D", system="Y", projection=bad_proj)

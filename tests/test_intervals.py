"""Synthetic canonical collection. No external release or numerical imports required."""
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from genetic_network.intervals import IntervalRelease, MarkerAxis, review_class
from genetic_network.model import Panel
from tests.test_identity import lines
from tests.test_pair_validation import arm, companion


class TestIntervals(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.reviews = dict(A="Pass", B="none", C="none", D="none", E="MERGE_PASS",
                            F="Pass", G="mt_unknown", H="warning", R="none")
        self.roster = [dict(genetic_id=x, master_id="person-" + x, role="PRIMARY")
                       for x in self.reviews]
        self.owners = {"CD": "one", "CE": "one", "EF": "one", "AC": "one", "GH": "two"}
        self.maps = {"one": "std", "two": "offset"}

    def release(self, change=None):
        graph = [dict(kind="panel", schema=1, name="fixture", build="GRCh37", min_cm=4,
                      protocol="canonical-registry-v1", maps=self.maps)]
        for x, review in self.reviews.items():
            graph.append(dict(kind="person", id=x, master_id="person-" + x, assay="test",
                              date="1000 CE", mean_ce=1000, review=review, reserved=x == "R",
                              root=x == "C", source_networks=["two" if x in "GH" else "one"]))
        span = [1, 10, 100, "1", "13"]
        for (a, b), owner in self.owners.items():
            graph.append(dict(kind="link", a=a, b=b, span=span, ref=owner + "/" + a + b,
                              map_id=self.maps[owner], network=owner))
        p = Panel(graph)
        arms = [arm(p, "AB", "hold")]
        reviews = lines(companion(p, {"CD": 1}, arms))
        header = dict(kind="regional_intervals", schema=1, policy="regional-intervals-v1",
                      release=p.digest, validation_sha256=sha256(reviews.encode()).hexdigest(),
                      build=p.build, pairs=1, intervals=2, support=dict(selected_window=1, baseline_only=1),
                      relation=dict(contains_selected=1, other_chromosome=1))
        row = dict(kind="pair", a="C", b="D", ref="one/CD", network="one", map_id="std",
                   pair_status="retained", selected=dict(span=span), intervals=[
                       dict(chrom=1, start_cm="-0.03", end_cm="17", relation="contains_selected",
                            support="selected_window"),
                       dict(chrom=2, start_cm="2", end_cm="19", relation="other_chromosome",
                            support="baseline_only")])
        if change:
            change(header, row)
        inputs = {
            "merged.jsonl": lines(graph),
            "maps.tsv": "source\tmap_id\none\tstd\ntwo\toffset\n",
            "identities.tsv": "id\tmaster_id\tassay\tnetworks\n",
            "context/merged/relationships.tsv":
                f"release\ta\tb\trelationship\n{p.digest}\tC\tD\tfull_sibling\n",
            "context/merged/pedigrees.jsonl": lines(arms),
            "context/merged/validation.jsonl": reviews,
            "context/merged/regional_intervals.jsonl": lines([header, row]),
        }
        table = "file\tbytes\tsha256\n"
        for name, data in inputs.items():
            path = self.root / name
            path.parent.mkdir(exist_ok=True, parents=True)
            raw = data.encode()
            path.write_bytes(raw)
            table += f"{name}\t{len(raw)}\t{sha256(raw).hexdigest()}\n"
        (self.root / "checksums.tsv").write_bytes(table.encode())
        return IntervalRelease(self.root, collection=sha256(table.encode()).hexdigest())

    def test_strict_default_and_explicit_pass_policy(self):
        source = self.release()
        index, selection = source.screen(self.roster)
        self.assertEqual(index, {"C": 2, "D": 3})
        self.assertEqual(selection.reasons[:2], ("held", "held"))
        wider, _ = source.screen(self.roster, reviews=("none", "pass"))
        self.assertEqual(set(wider), set("CDEF"))
        self.assertEqual([m.link.ref for m in source.measured(wider, additional_only=True)],
                         ["one/CE", "one/EF"])
        self.assertNotIn("one/AC", {m.link.ref for m in source.measured(self.reviews)})
        with self.assertRaises(ValueError):
            source.screen(self.roster, reviews=("other",))
        self.assertEqual(review_class("mt_unknown,X_unknown"), "lineage_unknown")
        self.assertEqual(review_class("mt_unknown,damage_unknown"), "damage_unknown")
        for note in ("Pass, archive warning", "PROVISIONAL_PASS", "mt_unknown,warning",
                     "Pass with warning", "identity hold on pairwise check", "new term"):
            self.assertEqual(review_class(note), "other")

    def test_archived_roster_retains_identity_holds_before_review_filter(self):
        source = self.release()
        index, identity = source.screen(self.roster)
        admitted = {self.roster[i]["genetic_id"] for i in identity.indices}
        self.assertEqual(admitted, set("CDEFGH"))
        self.assertEqual({m.link.ref for m in source.measured(admitted)},
                         {"one/CD", "one/CE", "one/EF", "two/GH"})
        self.assertEqual({m.link.ref for m in source.measured(index)}, {"one/CD"})

    def test_source_span_and_wider_candidate_remain_distinct(self):
        source = self.release()
        index, _ = source.screen(self.roster)
        m, = source.measured(index)
        self.assertEqual((m.status, m.tier, m.has_regional_screen), ("retained", "V1", True))
        self.assertEqual(m.span_on("std").end_cm, 13)
        row, = source.regional(index, map_id="std")
        self.assertEqual(row["intervals"][0]["end_cm"], "17")
        self.assertFalse(list(source.regional(index, map_id="offset")))
        self.assertFalse(list(source.regional({"C"}, map_id="std")))
        self.assertFalse(list(source.measured(index, additional_only=True)))
        with self.assertRaisesRegex(ValueError, "Different genetic maps"):
            m.span_on("offset")
        axis = MarkerAxis("GRCh37", "offset", 1, [2, 10, 11, 100, 100, 101])
        self.assertEqual(axis.positions_bp[axis.within(m)], (10, 11, 100, 100))
        self.assertEqual(MarkerAxis("GRCh37", "other", 1, [5, 200]).within(m), slice(1, 1))
        for build, chrom in (("GRCh38", 1), ("GRCh37", 2)):
            with self.assertRaises(ValueError):
                MarkerAxis(build, "other", chrom, [10]).within(m)
        with self.assertRaises(ValueError):
            MarkerAxis("GRCh37", "std", 1, [100, 10])

    def test_bindings_and_selected_window_must_agree(self):
        for change in (lambda h, r: h.update(validation_sha256="0"*64),
                       lambda h, r: h.update(intervals=3),
                       lambda h, r: r.update(map_id="offset"),
                       lambda h, r: r.update(network="two"),
                       lambda h, r: r.update(pair_status="unassessed"),
                       lambda h, r: r.update(b="E"),
                       lambda h, r: r["selected"].update(span=[1, 10, 101, 1, 13]),
                       lambda h, r: r["intervals"][0].update(end_cm="11")):
            with self.assertRaises(ValueError):
                self.release(change)
        self.owners["EF"] = "two"
        with self.assertRaisesRegex(ValueError, "Conflicting active maps"):
            self.release()

    def test_companion_files_are_digest_checked(self):
        for name in ("maps.tsv", "context/merged/relationships.tsv", "context/merged/regional_intervals.jsonl"):
            source = self.release()
            path = self.root / name
            path.write_bytes(path.read_bytes() + b"\n")
            with self.assertRaisesRegex(ValueError, "digest mismatch"):
                IntervalRelease(self.root, collection=source.registry.collection)

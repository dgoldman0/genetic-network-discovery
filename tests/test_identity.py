"""Synthetic merged release with repeated paths, local clusters and a cross-panel hold."""
from hashlib import sha256
from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from genetic_network.identity import Registry
from genetic_network.model import Panel, encode
from genetic_network.pedigrees.chains import shortest
from genetic_network.pedigrees.search import Layer
from tests.test_chronology import observation
from tests.test_pair_validation import arm, companion


def lines(rows):
    return "".join(encode(r) + "\n" for r in rows)


def profiles(names):
    return [(x, "person-" + x) for x in names]


class IdentityTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        people = [dict(kind="person", id=x, master_id=master, assay="test", date="1000 CE",
                       mean_ce=1000, review="reviewed", reserved=x == "R", root=x == "A",
                       source_networks=["one", "two"] if x == "C" else ["two" if x in "BD" else "one"])
                  for x, master in profiles("ABCDEFGHR")]
        # A and B share two neighbors. H is an unrelated route between the same neighbors.
        edges = [dict(kind="link", a=a, b=b, span=[1, 10, 100, 1, 9], ref=a+b)
                 for a, b in ("AC", "AD", "BC", "BD", "CH", "DH")]
        graph = [dict(kind="panel", schema=1, name="fixture", build="test", min_cm=4,
                      protocol="canonical-registry-v1"), *people, *edges]
        self.panel = Panel(graph)
        self.arms = [arm(self.panel, "AB", "hold"), arm(self.panel, "AE", "recorded"),
                     observation(self.panel, "B", 999)]
        reviews = companion(self.panel, {}, self.arms)
        self.reviews = "context/merged/validation.jsonl"
        self.ledger = "context/one/duplicate_clusters.tsv"
        header = "cluster_id\tsize\trepresentative\tdropped\n"
        self.files = {
            "merged.jsonl": lines(graph),
            "identities.tsv": "id\tmaster_id\tassay\tnetworks\nC\tperson-C\ttest\tone,two\n",
            self.ledger: header + "1\t3\tC\tc1,c2\n",
            "context/two/duplicate_clusters.tsv": header + "1\t2\tD\td1\n",
            "context/merged/pedigrees.jsonl": lines(self.arms),
            self.reviews: lines(reviews),
        }
        self.collection = self.write()
        self.registry = Registry(self.root, collection=self.collection)

    def write(self):
        index = "file\tbytes\tsha256\n"
        for name, text in self.files.items():
            path = self.root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            raw = text.encode()
            path.write_bytes(raw)
            index += f"{name}\t{len(raw)}\t{sha256(raw).hexdigest()}\n"
        (self.root / "checksums.tsv").write_bytes(index.encode())
        return sha256(index.encode()).hexdigest()

    def test_indirect_support_and_default_replay(self):
        original = Layer(self.panel, self.arms)
        def intermediaries(layer):
            return {path[1] for path in shortest(layer, endpoints=("C", "D"))}
        self.assertEqual(intermediaries(original), {"A", "B", "H"})
        layer = self.registry.layer
        self.assertEqual(intermediaries(layer), {"H"})
        self.assertEqual(layer.adj["C"], {"H"})
        self.assertTrue(layer.held(("A", "B")))
        self.assertEqual(self.registry.held, {"A", "B"})
        self.assertEqual(len(layer.panel.links), 6)
        self.assertEqual(layer.panel.digest, self.panel.digest)
        self.assertFalse(layer.births)
        for table in (layer.evidence, layer.links, layer.observed, layer.validation.pairs):
            self.assertTrue(all(self.registry.held.isdisjoint(k) for k in table))
        with self.assertRaises(ValueError):
            list(layer.rank(via="A"))
        with self.assertRaises(ValueError):
            list(layer.rank(between=("B", "E")))

    def test_reference_or_support_selection(self):
        rows = profiles("AACCDER") + profiles(["c1", "d1", "F", "G"])
        result = self.registry.screen(rows, roles=profiles("DF"), excluded=["person-E"])
        self.assertEqual(result.reasons, ("held", "held", "keep", "repeat", "excluded",
                                         "excluded", "reserved", "dropped", "dropped", "excluded", "keep"))
        self.assertEqual(result.indices, (2, 10))
        self.assertEqual(result.masters, ("person-C", "person-G"))
        self.assertEqual(result.collection, self.collection)
        self.assertEqual(result.release, self.panel.digest)
        self.assertEqual(result.profiles, tuple(rows))
        for group in (["A"], ["B"], ["c1", "c2"], ["d1"]):
            self.assertEqual(self.registry.screen(profiles(group)).indices, ())

    def test_role_and_split_checks(self):
        for x in ("A", "B", "R", "C", "d1", "c2"):
            with self.assertRaisesRegex(ValueError, "roles"):
                self.registry.screen([], roles=profiles(["C", "E", "F", x]))
        self.registry.check_splits(["C", "C", "c1", "c2"], ["D", "d1"], ["F"])
        for a, b in (("C", "c1"), ("c2", "c1"), ("F", "F"), ("d1", "D")):
            with self.assertRaisesRegex(ValueError, "splits"):
                self.registry.check_splits([a], ["E"], [b])
        with self.assertRaisesRegex(ValueError, "Unresolved"):
            self.registry.check_splits(["C"], ["unknown"])
        for profile in [("missing", "person-C"), ("C", "person-D"), ("A", "person-C")]:
            with self.assertRaisesRegex(ValueError, "Unresolved"):
                self.registry.screen([profile])
        with self.assertRaisesRegex(ValueError, "excluded"):
            self.registry.screen([], excluded=["C"])

    def test_registry_checks_each_input_even_when_exclusions_would_hide_it(self):
        with self.assertRaisesRegex(ValueError, "collection"):
            Registry(self.root, collection="0"*64)
        for name in self.files:
            with self.subTest(name=name):
                path = self.root / name
                path.write_text(self.files[name] + "\n")
                with self.assertRaises(ValueError):
                    Registry(self.root, collection=self.collection)
                path.write_text(self.files[name])
        for name, old, new in [
                ("identities.tsv", "one,two", "one"),
                ("identities.tsv", "person-C", "person-B"),
                ("identities.tsv", "test", "other"),
                ("merged.jsonl", "person-E", "person-C"),
                (self.ledger, "c1,c2", "c1,c1"),
                (self.ledger, "c1,c2", "d1,c2"),
                (self.ledger, "c1,c2", "F,c2"),
                (self.ledger, "\tC\t", "\tD\t"),
                (self.reviews, '"held"', '"unassessed"')]:
            with self.subTest(name=name, new=new):
                text = self.files[name]
                self.assertIn(old, text)
                self.files[name] = text.replace(old, new)
                with self.assertRaises(ValueError):
                    Registry(self.root, collection=self.write())
                self.files[name] = text

    @unittest.skipUnless(find_spec("numpy") and find_spec("genetic_kinship"), "Optional Kinship counts")
    def test_screen_before_reference_counting(self):
        import numpy as np
        from genetic_kinship.network import screened_reference_counts
        rows = profiles(["A", "C", "D", "C", "c1", "E", "R"])
        raw = np.array([[2, 0], [0, 1], [2, 3], [0, 1], [2, 2], [2, 0], [0, 0]])
        def count(data):
            return screened_reference_counts(self.registry, rows, data, roles=profiles("EFGH"))
        counts, selection = count(raw)
        self.assertEqual(selection.indices, (1, 2))
        np.testing.assert_array_equal(counts.observed, [2, 1])
        np.testing.assert_array_equal(counts.first, [1, .5])
        with self.assertRaisesRegex(ValueError, "row"):
            count(raw[:-1])
        raw[3] = [2, 1]
        with self.assertRaisesRegex(ValueError, "Conflicting"):
            count(raw)

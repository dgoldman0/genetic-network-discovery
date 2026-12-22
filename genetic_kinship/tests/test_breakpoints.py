"""Check the unphased model, hidden boundaries, carrier paths and read-only adapter."""
from importlib.util import find_spec
from itertools import product
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from genetic_kinship import review_breakpoints, review_carriers
from genetic_kinship.breakpoints import _fit, _prefix, _scores, _shapes, _weights
from genetic_kinship.carriers import _profile, _states
from genetic_kinship.copies import TRIPLE, _scores as original
from test_commands import read


def sample(n=240, k=3):
    i = np.arange(n)
    return dict(chrom=np.ones(n, int), cm=i*24/n, bp=i+10, tv=i%3 == 0,
                ones=np.full(n, 7), zeros=np.full(n, 11),
                calls=np.random.default_rng(71).integers(2, size=(n, k)))


class Review(unittest.TestCase):
    def test_numerical_identity_and_error(self):
        data = sample()
        ix = np.arange(240)
        f = np.full(len(ix), 7.5/19)
        scores = _scores(TRIPLE, data, ix, (0, 1, 2), 0)
        np.testing.assert_allclose(scores, original(TRIPLE, data["calls"], f), atol=1e-12)
        weights = _weights(TRIPLE, .01)
        p = weights @ np.array([.35**i*.65**j for i in range(4) for j in range(4)])
        np.testing.assert_allclose(p.sum(axis=0), 1)
        self.assertAlmostEqual(p[0, 0], (.65*.99+.35*.01)**3)
        self.assertFalse(np.allclose(scores, _scores(TRIPLE, data, ix, (0, 1, 2), .01)))

    def test_exhaustive_profile_and_replication(self):
        rng = np.random.default_rng(31)
        x = np.arange(22)
        grid = np.arange(4, 19)
        t, v = rng.normal(size=(2, len(x), 9))
        for _, _, path in _shapes():
            if len(path) == 1:
                continue
            expected = {}
            for a, b in product(grid, repeat=2):
                if not (b-a >= 2 if len(path) == 3 else b == a):
                    continue
                def direct(scores):
                    return (scores[:a, path[0]].sum() + scores[a:b, path[1]].sum()
                            + scores[b:, path[-1]].sum())
                expected[a,b] = direct(t), direct(v)
            best = max(expected, key=expected.get)
            near = [key for key, (value, _) in expected.items() if value >= expected[best][0]-2]
            bounds = [z for col in zip(*near) for z in (min(col), max(col))]
            indices, ts, tv = _fit(path, _prefix(t, x, grid), _prefix(v, x, grid))
            self.assertEqual(list(grid[list(indices)]), [*best, *bounds])
            np.testing.assert_allclose([ts, tv], expected[best], atol=1e-10)

    def test_hidden_and_empty_windows(self):
        d = sample()
        d["calls"][80:160, 0] = 2
        tables = review_breakpoints(d, (1, 0, 24))
        self.assertTrue(all(r["status"] == "insufficient_evidence" for r in tables["review"][0]))
        self.assertTrue(all(r["first_cm"] == "NA" for r in tables["models"][0]))
        self.assertTrue(all(r["common"] == "NA" for r in tables["profile"][0] if not r["observed"]))
        self.assertEqual(review_breakpoints(d, (1, 0, 8))["review"][0][0]["status"], "insufficient_span")
        self.assertFalse(review_breakpoints(d, (2, 0, 24))["models"][0])
        d["tv"][:] = False
        self.assertEqual(review_breakpoints(d, (1, 0, 24))["review"][0][0]["tv_margin"], "NA")
        for bad in (sample(k=2), sample(k=5), dict(sample(), cm=np.zeros(2))):
            with self.assertRaises(ValueError):
                review_breakpoints(bad, (1, 0, 24))
        d.pop("bp")
        with self.assertRaises(ValueError):
            review_carriers(d, (1, 0, 8))

    def test_change_directions_and_omissions(self):
        d = sample(12000, 4)
        calls = d["calls"]
        for who, sl in ((1, slice(0, 6000)), (2, slice(6000, None))):
            calls[sl, who] = calls[sl, 0]
        first = review_breakpoints(d, (1, 0, 24))
        swapped = review_breakpoints(dict(d, calls=calls[:, [0, 2, 1, 3]]), (1, 0, 24))
        a, b = [tab["review"][0][0] for tab in (first, swapped)]
        self.assertEqual((a["first_fit"], b["first_fit"]), ("switch/forward", "switch/reverse"))
        self.assertEqual(a["parental_origin"], "unidentified")
        self.assertEqual({r["columns"] for r in first["review"][0]}, {"1,2,3","1,2,4","1,3,4"})
        self.assertEqual(len(first["review"][0]), 12)
        row, = [r for r in first["models"][0] if r["model"] == "switch" and r["direction"] == "forward"
                and r["selection"] == "full" and not r["error"] and r["columns"] == "1,2,3"]
        self.assertAlmostEqual(row["first_cm"], 12, delta=.25)

    def test_carrier_path_against_enumeration(self):
        for n in (3, 4):
            groups, _ = _states(n)
            values = np.random.default_rng(n).normal(size=(3, len(groups)))
            best = np.full_like(values, -np.inf)
            for trial in product(range(len(groups)), repeat=3):
                pairs = list(zip([len(groups)-1, *trial], trial))
                if all(set(groups[b]) <= set(groups[a]) for a, b in pairs):
                    score = sum(values[i,b]-4*(a != b) for i, (a, b) in enumerate(pairs))
                    for i, state in enumerate(trial):
                        best[i, state] = max(best[i, state], score)
            np.testing.assert_allclose(best, _profile(values, groups))

    def test_half_open_bins_and_missing_people(self):
        d = sample(48, 4)
        d["calls"][:2, 3] = 2
        rows = review_carriers(d, (1, 1, 23))["carriers"][0]
        raw = [r for r in rows if r["markers"] == "all" and not r["error"] and r["selection"] == "full"]
        self.assertEqual({r["omitted"] for r in raw}, set(range(5)))
        self.assertEqual([r["observed"] for r in raw if r["omitted"] == 4][:4], [1, 1, 1, 1])
        self.assertEqual([r["observed"] for r in raw if r["omitted"] == 0][:4], [0, 0, 1, 1])
        self.assertTrue(all(r["favored"] == "NA" for r in rows if not r["observed"]))


@unittest.skipUnless(find_spec("genetic_network") and find_spec("genetic_network.junctions"),
                     "Optional Discovery adapter")
class Command(unittest.TestCase):
    def test_inventory_boundaries_and_witnesses(self):
        from genetic_network.loci import report
        from genetic_network.model import Panel, encode
        from genetic_network.workflow import export
        ids = list("ABCD")
        rows = [dict(kind="panel", schema=1, name="test", build="test", min_cm=4)]
        rows.extend(dict(kind="person", id=i, assay=i, mean_ce=1, date="1 CE", root=False,
                         reserved=False, review="ok") for i in ids)
        for b, span in (("B", [1, 30, 100, 0, 10]), ("C", [1, 110, 229, 11, 24])):
            rows.append(dict(kind="link", a="A", b=b, span=span, ref="witness"+b))
        panel = Panel(rows)
        arm = dict(kind="arm", evidence="parent_child", a="A", b="B", parent="A",
                   release=panel.digest, source="test", copy="unknown", markers=None, detection=None)
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            path, inv, obs, out, arms = [root/x for x in ("panel","inv","obs.npz","out","arms")]
            export(report(panel, records=[arm], junctions=2), inv)
            key = read(inv,"junctions")[0]["junction"]
            path.write_text("".join(encode(r)+"\n" for r in rows))
            arms.write_text(encode(arm)+"\n")
            def invoke(*args, command="breakpoints", folder=out, **changes):
                values = dict(release=panel.digest, people=ids, assays=ids, marker_stage="unspaced",
                              **sample(k=4))
                np.savez(obs, **(values | changes))
                return subprocess.run([sys.executable, "-B", "-m", "genetic_kinship", command, path,
                                       "--people", *ids, "--evidence", arms, "--observations", obs,
                                       "--out", folder, *args], capture_output=True, text=True)
            choice = ("--junction", inv, key)
            for bad in (dict(assays=ids[::-1]), dict(people=ids[::-1]), dict(release="bad"),
                        dict(marker_stage="spaced")):
                self.assertNotEqual(invoke(*choice, **bad).returncode, 0)
            arms.write_text(encode(dict(arm, evidence="hold", parent="unknown", a="C", b="D")))
            self.assertIn("Identity hold", invoke(*choice).stderr)
            arms.write_text(encode(dict(arm, source="other")))
            self.assertIn("pedigree evidence", invoke(*choice).stderr)
            arms.write_text(encode(arm)+"\n")
            junctions = inv/"junctions.tsv"
            original = junctions.read_text()
            junctions.write_text(original.replace("witnessB","altered"))
            self.assertIn("witnesses", invoke(*choice).stderr)
            junctions.write_text(original)
            self.assertFalse(out.exists())
            before = [p.read_bytes() for p in (path, arms, junctions)]
            result = invoke(*choice)
            self.assertEqual(result.returncode, 0, result.stderr)
            row = read(out,"review")[0]
            self.assertEqual(int(row["ts"])+int(row["tv"]), 200)
            self.assertEqual(read(out, "summary")[0]["status"], "review_only")
            self.assertNotEqual(invoke(*choice).returncode, 0)
            r = invoke("--window","1","0","24","--parent-child","--check-order","--split-bp","100",
                       command="copies", folder=root/"roles")
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual(len(read(root/"roles","order")), 14)
            self.assertEqual(before, [p.read_bytes() for p in (path, arms, junctions)])

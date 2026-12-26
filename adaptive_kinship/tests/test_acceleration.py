"""Check diploid decoding, compact regional results, and optional device parity."""
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from adaptive_kinship import adaptive, gpu, panels, regional
from adaptive_kinship.__main__ import main
from adaptive_kinship.background_measures import fingerprint, plan
from synthetic_panel import fixture


class HostChecks(unittest.TestCase):
    def test_fragmented_grid_padding_and_controls(self):
        # All 256 packed bytes occur. The final call is followed by padding.
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            ids = [str(k) for k in range(17)]
            roster, archive, snp = [root / name for name in ("panel.tsv", "panel.npz", "markers.snp")]
            panels.write(roster, [dict(genetic_id=x, master_id=x, role="PRIMARY" if x != "3" else "SELF_CTRL")
                                  for x in ids])
            packed = np.arange(256, dtype=np.uint8) ^ np.arange(17, dtype=np.uint8)[:, None]*13
            packed[:, 1] = 255
            packed[:, 2] = 0
            np.savez(archive, genetic_id=ids, packed_mat=packed)
            raw = np.delete(packed, 3, axis=0)
            calls = np.column_stack([(raw[:, j//4] >> (6-2*(j%4))) & 3 for j in range(1021)])
            n = (calls != 3).sum(axis=0)
            f = np.where(calls == 3, 0, calls).sum(axis=0) / (2*np.maximum(n, 1))
            hs = 2*f*(1-f)
            chrom = 1+np.arange(calls.shape[1])//47
            for gap in (0, 101, 5):
                grid = chrom.copy()
                if gap:
                    grid[::gap] = 23
                snp.write_text("".join(f"s{j} {c} .1 {j+1} A C\n" for j, c in enumerate(grid)))
                p = panels.load_panel(roster, archive, snp)
                keep = (grid < 23) & (n >= 8) & (hs >= .02)
                np.testing.assert_array_equal(p.g, calls[:, keep])
                np.testing.assert_array_equal(p.freq, f[keep])
                np.testing.assert_array_equal(p.hs, hs[keep])
                self.assertTrue(p.g.flags.c_contiguous)

    def test_chunk_order_and_compact_factors(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp) / "input"
            fixture(folder)
            p = panels.load_panel(folder/"panel.tsv", folder/"panel.npz", folder/"markers.snp")
            stats = panels.moments(p)
            fit = adaptive.cross_fit(stats)
            adaptive.apply_quality(fit, p.rows)
            func = regional.compiler(tmp)
            args = p, stats, fit, func
            dense, report = regional.regional_fit(*args)
            signature = fingerprint(p, fit, dense)
            for size in (17, 1000):
                thin, checks = regional.regional_fit(*args, batch_size=size, retain=lambda d: d["trigger"])
                self.assertNotEqual(signature, fingerprint(p, fit, thin))
                self.assertEqual(checks, report)
                keep = np.flatnonzero(dense["trigger"])
                self.assertLess(len(keep), len(dense["i"]))
                self.assertGreater(len(keep), 0)
                np.testing.assert_array_equal(thin["factor_pairs"], keep)
                for k, values in dense.items():
                    expected = values[:, keep] if k == "factor" else values
                    np.testing.assert_array_equal(thin[k], expected)
            with patch("adaptive_kinship.background_measures.CAP", 20):
                sampled, _ = regional.regional_fit(*args, batch_size=11,
                    retain=lambda d: np.logical_or.reduce(plan(p, d)))
                keep = np.flatnonzero(np.logical_or.reduce(plan(p, dense)))
                np.testing.assert_array_equal(sampled["factor_pairs"], keep)
                np.testing.assert_array_equal(sampled["factor"], dense["factor"][:, keep])
            empty, _ = regional.regional_fit(*args, batch_size=21,
                                             retain=lambda d: np.zeros_like(d["trigger"]))
            self.assertEqual(empty["factor"].shape, (2, 0, len(report)//2))
            with self.assertRaisesRegex(ValueError, "one boolean"):
                regional.regional_fit(*args, retain=lambda d: d["i"])

    def test_reject_pseudo_haploid_counter(self):
        with self.assertRaisesRegex(ValueError, "diploid"):
            panels.statistics(np.array([[2]], np.uint8), np.array([.5]), gpu.GpuCounter())

    def test_options_and_missing_driver(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp)/"out"
            args = ["stability", "--roster", "x", "--archive", "x", "--snp", "x", "--out", str(out)]
            for opts in (["--gpu-memory-mib", "1"], ["--count-backend", "cuda", "--gpu-memory-mib", "0"],
                         ["--pair-batch-size", "0"], ["--pair-batch-size", str(2**31)]):
                log = StringIO()
                with redirect_stderr(log), self.assertRaises(SystemExit):
                    main(args+opts)
                self.assertIn("size", log.getvalue())
                self.assertFalse(out.exists())
        with patch("ctypes.CDLL", side_effect=OSError("missing")):
            with gpu.counter() as device:
                self.assertIsNone(device)
            for backend in ("cuda", "rocm"):
                with self.assertRaisesRegex(RuntimeError, "--count-backend numpy"):
                    with gpu.counter(backend):
                        self.fail("Missing runtime must stop the GPU run")


class DeviceChecks:
    def test_diploid_counts_and_weighted_expectations(self):
        rng = np.random.default_rng(43)
        with gpu.counter(self.backend, 1) as device:
            for rows, sites in [(4, 1), (61, 31), (65, 33), (133, 16387), (513, 1151)]:
                g = rng.integers(0, 4, size=(rows, sites), dtype=np.uint8)
                g[:4] = np.arange(4)[:, None]
                h = rng.uniform(.02, .5, sites)
                for x in (g, g[::-1, ::2]):
                    weights = h[:x.shape[1]]
                    for cpu, actual in zip(panels.statistics(x, weights), panels.statistics(x, weights, device)):
                        np.testing.assert_array_equal(cpu, actual)
                self.assertLessEqual(device.workspace_bytes, 1 << 20)
            with self.assertRaisesRegex(ValueError, "dimensions"):
                large = np.broadcast_to(np.uint8(0), (1, 2**23+1))
                device(large, large)
        self.assertEqual(device.workspace_bytes, 0)

    def test_commands_replay_cpu_and_caches(self):
        with TemporaryDirectory() as tmp, redirect_stdout(StringIO()):
            root = Path(tmp)
            folder = root/"input"
            fixture(folder, family=True)
            common = ["--roster", str(folder/"panel.tsv"), "--archive", str(folder/"panel.npz"),
                      "--snp", str(folder/"markers.snp")]
            device = ["--count-backend", self.backend, "--gpu-memory-mib", "1"]
            for mode, options in (("screen", ["--all-pairs"]), ("stability", ["--workers", "2"]),
                                  ("first-degree", ["--pair", "S10", "S11", "--pair", "S09", "S10"]),
                                  ("background", ["--cache", str(root/"checkpoints")])):
                args = [mode, *common, "--out", str(root/mode), *options]
                main(args)
                batch = [] if mode == "screen" else ["--pair-batch-size", "19"]
                if mode == "background":
                    args[-1] = str(root/"new-checkpoints")
                else:
                    args += ["--moments", str(root/(mode+".npz"))]
                main(args+device+batch+["--replay"])
                if mode in ("screen", "background"):
                    main(args+["--replay"])


@unittest.skipUnless(os.environ.get("ADAPTIVE_TEST_CUDA") == "1", "requires CUDA")
class CudaChecks(DeviceChecks, unittest.TestCase):
    backend = "cuda"


@unittest.skipUnless(os.environ.get("ADAPTIVE_TEST_ROCM") == "1", "requires ROCm")
class RocmChecks(DeviceChecks, unittest.TestCase):
    backend = "rocm"

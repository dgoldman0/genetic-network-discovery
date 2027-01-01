"""Independent two-bit encoding, padding and panel round trips."""
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from adaptive_kinship.bundle import digest
from adaptive_kinship.packed import load_packed_panel, pack_dosage, unpack_dosage


class PackedRows(unittest.TestCase):
    def test_every_byte_and_partial_ending(self):
        # Lexicographic quartets of base-four digits encode the bytes 0 to 255.
        calls = np.array(list(product(range(4), repeat=4)), dtype=np.uint8)
        for width in range(1, 5):
            with self.subTest(width=width):
                src = calls[:, :width]
                packed = pack_dosage(src)
                self.assertEqual(packed.dtype, np.uint8)
                self.assertEqual(packed.shape, (256, 1))
                padding = (1 << (2 * (4 - width))) - 1
                np.testing.assert_array_equal(packed[:, 0], np.arange(256) | padding)
                np.testing.assert_array_equal(
                    unpack_dosage(packed, np.arange(256), np.arange(width)), src)

    def test_preserve_order_in_read_only_view(self):
        original = np.array([[2, 3, 2, 1, 0], [0, 0, 1, 2, 3]], dtype=np.uint8)
        source = original[::-1, ::-1]
        source.setflags(write=False)
        packed = pack_dosage(source)
        np.testing.assert_array_equal(packed, [[0xE4, 0x3F], [0x1B, 0xBF]])
        self.assertFalse(np.shares_memory(source, packed))
        np.testing.assert_array_equal(unpack_dosage(packed, [1, 0], [4, 3, 2, 1, 0]), original)

    def test_panel_round_trip(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "panel.tsv").write_text("genetic_id\tmaster_id\nB\t2\nA\t1\n")
            markers = root / "markers.snp"
            markers.write_text("a 1 .02 20 C A\nb 1 .01 10 C G\nc 1 .03 30 C T\n"
                               "d 2 .02 20 A T\ne 2 .03 30 A G\n")
            calls = np.array([[0, 1, 2, 3, 2], [3, 3, 3, 3, 3]], dtype=np.uint8)
            np.savez(root / "panel.npz", genetic_id=["B", "A"], snp_sha256=digest(markers),
                     packed_mat=pack_dosage(calls))
            packed, roster, tv = load_packed_panel(root)
            self.assertEqual([r["genetic_id"] for r in roster], ["B", "A"])
            np.testing.assert_array_equal(packed, [[0x1B, 0xBF], [0xFF, 0xFF]])
            np.testing.assert_array_equal(unpack_dosage(packed, [0, 1], np.arange(5)), calls)
            np.testing.assert_array_equal(tv[1][1], [1, 0])

    def test_reject_ambiguous_or_invalid_input(self):
        calls = np.array([[0, 1, 2, 3]], dtype=np.uint8)
        for bad in ([[1]], calls[0], calls[None, :], calls[:0], calls[:, :0],
                    calls.astype(float), calls.astype(bool), np.array([[-1]]),
                    np.array([[0, 1, 2, 3, 4]], dtype=np.uint8),
                    np.array([[255]], dtype=np.uint8), np.ma.masked_equal(calls, 0)):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                pack_dosage(bad)


if __name__ == "__main__":
    unittest.main()

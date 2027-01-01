"""Check selected calls against known bytes, with no reference panel."""
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
import warnings
from zipfile import ZipFile

import numpy as np

from adaptive_kinship.mapped import selected_calls


class Mapped(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.path = Path(directory.name) / "panel.npz"
        self.ids = ["A", "B", "C"]
        self.markers = sha256(b"A G\nG T\nT C\nT G\nC A\n").hexdigest()
        self.packed = np.array([[27, 63], [228, 127], [255, 191]], dtype="u1")
        self.fields = dict(genetic_id=self.ids, snp_sha256=self.markers, packed_mat=self.packed)
        np.savez(self.path, **self.fields)

    def read(self, **kw):
        args = dict(ids=self.ids, marker_digest=self.markers,
                    archive_digest=sha256(self.path.read_bytes()).hexdigest(),
                    columns=[4, 0, 1, 2, 3, 4], marker_count=5, block_rows=2)
        return selected_calls(self.path, **(args | kw))

    def test_order_missing_padding_partial_block_and_read_only(self):
        expected = [[0, 0, 1, 2, 3, 0], [1, 3, 2, 1, 0, 1], [2, 3, 3, 3, 3, 2]]
        real = np.memmap
        shapes = []

        def checked(*args, **kw):
            a = real(*args, **kw)
            self.assertFalse(a.flags.writeable)
            shapes.append(a.shape)
            return a

        with patch("adaptive_kinship.mapped.np.memmap", checked):
            np.testing.assert_array_equal(self.read(), expected)
        self.assertEqual(shapes, [(2, 2), (1, 2)])
        np.testing.assert_array_equal(self.read(block_rows=4), expected)

    def test_member_length_and_order(self):
        # Both a short and an overlong NPY payload can reside inside a valid ZIP.
        with ZipFile(self.path) as z:
            members = {k: z.read(k) for k in z.namelist()}
        payload = BytesIO()
        np.lib.format.write_array(payload, self.packed, version=(2, 0))
        raw = payload.getvalue()
        for value in (raw[:-1], raw+b"x", raw):
            with ZipFile(self.path, "w") as z:
                for name, data in members.items():
                    z.writestr(name, value if name == "packed_mat.npy" else data)
            if value == raw:
                self.assertEqual(self.read().shape, (3, 6))
            else:
                with self.assertRaisesRegex(ValueError, "byte length"):
                    self.read()

    def test_compression_missing_member_bad_layout(self):
        np.savez_compressed(self.path, **self.fields)
        with self.assertRaisesRegex(ValueError, "stored matrix"):
            self.read()
        for name in self.fields:
            np.savez(self.path, **{k: v for k, v in self.fields.items() if k != name})
            with self.assertRaises(ValueError):
                self.read()
        for matrix in (self.packed[:, :1], self.packed.astype(float), np.asfortranarray(self.packed)):
            np.savez(self.path, **(self.fields | {"packed_mat": matrix}))
            with self.assertRaisesRegex(ValueError, "layout"):
                self.read()

    def test_identity_mutation_and_invalid_column(self):
        other = sha256(b"G A\nG T\nT C\nT G\nC A\n").hexdigest()
        for change in (dict(ids=self.ids[::-1]), dict(marker_digest=other), dict(columns=[5]),
                       dict(columns=[-1]), dict(block_rows=0), dict(marker_digest="invalid"),
                       dict(columns=[]), dict(columns=[0.5]), dict(ids=["A", "B", "A"]),
                       dict(columns=np.ma.array([0, 1], mask=[True, False]))):
            with self.assertRaises(ValueError):
                self.read(**change)
        pin = sha256(self.path.read_bytes()).hexdigest()
        self.packed[0, 0] ^= 1
        np.savez(self.path, **self.fields)
        with self.assertRaisesRegex(ValueError, "digest"):
            self.read(archive_digest=pin)

    def test_ambiguous_member_and_changed_file(self):
        with patch("adaptive_kinship.mapped._stamp", side_effect=[1, 2]):
            with self.assertRaisesRegex(ValueError, "changed during access"):
                self.read()
        with ZipFile(self.path, "a") as z, warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="Duplicate name")
            z.writestr("packed_mat.npy", z.read("packed_mat.npy"))
        with self.assertRaisesRegex(ValueError, "ambiguous"):
            self.read()

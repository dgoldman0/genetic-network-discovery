"""Every packed consumer must validate the original roster before filtering."""
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from adaptive_kinship.bundle import digest
from adaptive_kinship.packed import load_packed_panel
from tools import merge_panels, prescreen_global, scan_consensus, select_cohort


class BundleChecks(unittest.TestCase):
    def test_reject_unbound_or_misaligned_packed_data(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "panel.tsv").write_text("genetic_id\tmaster_id\trole\n" + "".join(
                f"{name}\t{name}\t{'SELF_CTRL' if name == 'E' else 'PRIMARY'}\n" for name in "ABCDE"))
            markers = root / "markers.snp"
            markers.write_text("".join(f"m{i} 1 .01 {i} A T\n" for i in range(1, 6)))
            good = dict(genetic_id=list("ABCDE"), packed_mat=np.zeros((5, 2), np.uint8),
                        snp_sha256=digest(markers))
            readers = (merge_panels.load_bundle, select_cohort.load_bundle_dir, load_packed_panel,
                       prescreen_global.load_packed_bundle, scan_consensus.open_packed_bundle)
            archive = root / "panel.npz"
            np.savez(archive, **good)
            for read in readers:
                read(root)
            for case, change in (
                ("extra row", dict(packed_mat=np.zeros((6, 2), np.uint8))),
                ("missing control", dict(packed_mat=np.zeros((4, 2), np.uint8))),
                ("wrong width", dict(packed_mat=np.zeros((5, 1), np.uint8))),
                ("wrong type", dict(packed_mat=np.zeros((5, 2), np.int8))),
                ("order", dict(genetic_id=list("ABCED"))),
                ("numeric IDs", dict(genetic_id=np.arange(5))),
                ("wrong digest", dict(snp_sha256="0"*64)),
                ("missing digest", {}),
            ):
                data = {**good, **change}
                if not change:
                    del data["snp_sha256"]
                np.savez(archive, **data)
                for read in readers:
                    with self.subTest(case=case, reader=read.__name__), self.assertRaises(ValueError):
                        read(root)
            (root / "panel.tsv").write_text("genetic_id\tmaster_id\n" + "".join(
                f"{name}\t{name}\n" for name in "ABCDD"))
            np.savez(archive, **{**good, "genetic_id": list("ABCDD")})
            for read in readers:
                with self.subTest(case="duplicate IDs", reader=read.__name__), self.assertRaises(ValueError):
                    read(root)

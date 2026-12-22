"""Exercise location requirements independently of marker thinning."""
import unittest

from adaptive_kinship.location import audit, coincident, location_disposition


def tract(mode, start, end, chrom=1):
    return dict(chrom=chrom, mode=mode, start_cm=start, end_cm=end)


class Location(unittest.TestCase):
    h = dict(tract_k1_alt_all=.4, tract_k1_ref_all=.5, llr_all=12., llr_tv=10.,
             ibd_cm_all=150., ibd_cm_tv=100., max_tract_all=90., max_tract_tv=60.)

    def test_different_places(self):
        tracts = [tract("all", 0, 55), tract("tv", 55, 140), tract("tv", 0, 55, 2)]
        self.assertEqual(coincident(tracts), [])
        self.assertEqual(location_disposition(self.h, tracts, "segment"), "genome")

    def test_union_and_boundaries(self):
        tracts = [tract("all", 1, 40), tract("all", 22.32, 38),
                  tract("tv", 28, 50), tract("tv", 15, 27.99),
                  tract("all", 1, 40, 2), tract("tv", 28.01, 60, 2)]
        self.assertEqual(coincident(tracts), [(1, 1500, 2799), (1, 2800, 4000), (2, 2801, 4000)])
        r = audit(self.h, tracts, "segment")
        self.assertEqual((r["any_12"], r["total_cm"], r["joint"]), (1, 24.99, 0))

    def test_partial_and_exact(self):
        for start, weak, joint in [(0, 1, 1), (10, 1, 1), (10.01, 1, 0),
                                   (48, 1, 0), (48.01, 0, 0)]:
            r = audit(self.h, [tract("all", 0, 60), tract("tv", start, 100)], "segment")
            self.assertEqual((r["any_12"], r["joint"]), (weak, joint))
        self.assertEqual(self.h["ibd_cm_all"], 150.)

    def test_no_promotion(self):
        tracks = [tract("all", 0, 110), tract("tv", 0, 110)]
        for status in ("genome", "asymmetric", "check_identity", "segment"):
            self.assertEqual(location_disposition(self.h, tracks, status), status)

    def test_preserve_likelihood_and_allele_checks(self):
        tracks = [tract("all", 0, 110), tract("tv", 0, 110)]
        for issue in (dict(tract_k1_alt_all=.14), dict(llr_all=5.), dict(llr_tv=2.)):
            self.assertFalse(audit(dict(self.h, **issue), tracks, "segment")["joint"])

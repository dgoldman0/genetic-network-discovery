"""Examples where a first choice would hide uncertainty in the supplied histories."""
import unittest

import numpy as np

from genetic_kinship.experimental import Fit
from genetic_kinship.reporting import assess, describe


def fit(**columns):
    """Build chromosome contributions directly so the margins are exact."""
    n = len(next(iter(columns.values()))) if columns else 0
    scores = {k: np.pad(np.asarray(v, dtype=float), (0, 22-n)) for k, v in columns.items()}
    return Fit(n, n, tuple(range(1, n+1)), scores)


class Reporting(unittest.TestCase):
    def test_boundary_and_ties(self):
        view = describe(fit(b=(0, 0), a=(1, 1)))
        self.assertEqual(view.status, "close_alternatives")
        self.assertEqual((view.leaders, view.retained, view.gap), (("a",), ("a", "b"), 2))
        tied = describe(fit(b=(1, 1), a=(1, 1.000001), c=(0, .5)))
        self.assertEqual(tied.status, "tied")
        self.assertEqual(tied.leaders, ("a", "b"))
        self.assertEqual(tied.retained, ("a", "b", "c"))
        self.assertIsNone(describe(fit()).gap)
        with self.assertRaises(ValueError):
            describe(fit(a=(np.nan,), b=(0,)))

    def test_close_alternative_on_either_map_blocks_preference(self):
        decisive = fit(a=(5, 4), b=(1, 1))
        for other in (fit(a=(1, 1), b=(2, 1)), fit(a=(2, 1), b=(2, 1)), fit(a=(2, 2), b=(2, 1))):
            for left, right in ((decisive, other), (other, decisive)):
                report = assess(dict(all=left, tv=right))
                self.assertEqual(report.status, "ambiguous")
                self.assertIsNone(report.preference)
                self.assertEqual(report.different_leaders, other.top != decisive.top)

    def test_conflicting_and_missing_selections(self):
        best = fit(a=(3, 3), b=(0, 0))
        other = fit(a=(0, 0), b=(3, 3))
        report = assess(dict(all=best, tv=other))
        self.assertEqual(report.status, "marker_disagreement")
        self.assertTrue(report.different_leaders)
        self.assertIsNone(report.preference)
        report = assess(dict(all=best, tv=fit()))
        self.assertEqual(report.status, "insufficient_data")
        self.assertEqual(report.all.leaders, ("a",))
        self.assertEqual(report.tv.retained, ())
        self.assertIsNone(report.preference)
        self.assertIsNone(report.different_leaders)
        with self.assertRaises(ValueError):
            assess(dict(all=best, tv=fit(a=(0, 0), c=(1, 1))))

    def test_omission_identifies_the_alternative_even_when_the_leader_survives(self):
        sample = fit(a=(1.25, 1.5), b=(0, 0), c=(-4, -4))
        view = describe(sample)
        self.assertEqual(view.retained, ("a",))
        self.assertEqual(view.changed_leaders, ())
        self.assertEqual(view.changed_retained, (1, 2))
        self.assertEqual([c.gap for c in view.changes], [1.5, 1.25])
        for change in view.changes:
            self.assertEqual(change.leaders, ("a",))
            self.assertEqual(change.retained, ("a", "b"))

    def test_missing_comparisons(self):
        for sample, status in ((fit(a=(1, 2)), "one_candidate"),
                               (fit(a=(5,), b=(0,)), "sensitivity_unavailable")):
            result = assess(dict(all=sample, tv=sample))
            self.assertEqual(result.status, status)
            self.assertFalse(result.all.tested)
            self.assertIsNone(result.preference)

    def test_omission_opens_a_close_alternative_or_reverses_the_lead(self):
        stable = fit(a=(4, 3), b=(0, 0))
        for changed, leaders in ((fit(a=(4, 1), b=(0, 0)), ()),
                                 (fit(a=(6, 0), b=(0, 3)), (1,))):
            result = assess(dict(all=stable, tv=changed))
            self.assertEqual(result.status, "chromosome_sensitive")
            self.assertEqual(result.tv.changed_retained, (1,))
            self.assertEqual(result.tv.changed_leaders, leaders)
            self.assertIsNone(result.preference)
        result = assess(dict(all=stable, tv=stable))
        self.assertEqual(result.status, "stable_preference")
        self.assertEqual(result.preference, "a")
        self.assertEqual(result.decision, "review_only")


if __name__ == "__main__":
    unittest.main()

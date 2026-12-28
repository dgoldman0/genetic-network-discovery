"""Check conditional alleles by enumeration, then test the held-out interval interface."""
from itertools import combinations, product
import unittest

import numpy as np

from genetic_kinship.reconstruction import (
    FrequencyModel, METHODS, Prior, STATES, prepare, reconstruct,
)
from genetic_kinship.reconstruction._path import block_evidence, orient, smooth
from genetic_kinship.reconstruction._sites import ASSIGNMENTS, PAIR_PRIOR, PRIOR, conditional


def enumerate_site(labels, calls, model, k, n):
    """Draw only distinct founders, using sequential beta prediction for local drift."""
    names = sorted(set("".join(labels)))
    strength = (1 - model.drift) / model.drift
    marginal = 0.
    totals = np.zeros((calls.shape[1], 4))
    for q, mass in zip(model.prior.frequency, model.prior.weight):
        r = model.reference_error + (1 - 2*model.reference_error)*q
        outside = mass * r**k * (1-r)**(n-k)
        marginal += outside
        for bits in product((0, 1), repeat=len(names)):
            alleles = dict(zip(names, bits))
            weight = outside
            for i, bit in enumerate(bits):
                p = (strength*q + sum(bits[:i])) / (strength+i)
                weight *= p if bit else 1-p
            other = (strength*q + sum(bits)) / (strength+len(names))
            likelihood = np.full(calls.shape[1], weight)
            for (a, b), code in zip(labels, calls):
                p = model.error + (1-2*model.error) * (alleles[a] + alleles[b]) / 2
                likelihood *= np.choose(code, [1-p, .5, p, 1.])
            totals += likelihood[:, None] * [1., alleles["a"], alleles["b"], other]
    return totals[:, 0] / marginal, totals[:, 1:] / totals[:, :1]


class CalculationTests(unittest.TestCase):
    def test_states_and_local_posterior(self):
        def signature(triple):
            p, a, b = map(set, triple)
            return tuple(map(len, (p & a, p & b, a & b, p & a & b)))

        possible = {signature(x) for x in product(combinations(range(6), 2), repeat=3)}
        self.assertEqual(possible, {signature(x) for x in ASSIGNMENTS.values()})
        self.assertEqual(len(STATES), len(possible))
        model = FrequencyModel(error=.014, reference_error=.006, drift=.047,
                               prior=Prior([.001, .04, .15], [1, 3, 2]))
        calls = np.array(list(product(range(4), repeat=3)), dtype=np.uint8).T
        ref = prepare(np.ones(64), np.full(64, 80), mode="extend", model=model)
        probability, mean = conditional(ref, calls)
        binary = np.isin(calls, (0, 2)).all(axis=0)
        np.testing.assert_allclose(probability[binary, :16].sum(axis=0), 1.)
        # Each single fit ignores one column, so sum over its four distinct draws.
        np.testing.assert_allclose(probability[binary & (calls[2] == 0), 16:19].sum(axis=0), 1.)
        np.testing.assert_allclose(probability[binary & (calls[1] == 0), 19:].sum(axis=0), 1.)
        for j, state in enumerate(ASSIGNMENTS.values()):
            likelihood, expected = enumerate_site(state, calls, model, 1, 80)
            np.testing.assert_allclose(probability[:, j], likelihood, rtol=1e-13)
            np.testing.assert_allclose(mean[:, j], expected, rtol=1e-13)
        # A rare donor observation changes the local distribution of an
        # independent draw. An entirely absent family leaves it unchanged.
        self.assertGreater(mean[47, 0, 2], ref.mean[47])
        np.testing.assert_allclose(mean[-1], ref.mean[-1])

    def test_paths_by_enumeration(self):
        prior = np.array([.25, .75])
        evidence = np.array([[1., -1.], [-3., 0.], [.3, .6], [-.8, .5]])
        path = smooth(evidence, prior)
        truth = np.zeros((3, 4, 2))
        for states in product(range(2), repeat=4):
            weight = prior[states[0]]
            for t, state in enumerate(states):
                weight *= np.exp(evidence[t, state])
                if t:
                    weight *= .04 * prior[state] + .96 * (state == states[t-1])
            for t, state in enumerate(states):
                truth[0, t, state] += weight
                if t and states[t-1] == state:
                    truth[1, t, state] += weight
                if t < 3 and states[t+1] == state:
                    truth[2, t, state] += weight
        np.testing.assert_allclose(path.probability, truth[0] / truth[0].sum(axis=1, keepdims=True))
        np.testing.assert_allclose(path.left, truth[1] / truth[0])
        np.testing.assert_allclose(path.right, truth[2] / truth[0])

    def test_orientation_averages_runs_after_combining_both_flanks(self):
        prior = np.array([.25, .75])
        path = smooth(np.zeros((24, 2)), prior)
        evidence = np.zeros((24, 2))
        odds = np.array([[4., .25], [.5, 3.]])
        evidence[[5, 16]] = np.log(odds)
        expected = np.zeros((8, 2))
        for i, t in enumerate(range(8, 16)):
            distance = np.array([[t-5], [16-t]])
            reaches = (.96 + .04*prior)**distance
            message = .5 + np.exp(-.02*distance) * (odds / (1+odds) - .5)
            for contact in product((False, True), repeat=2):
                visible = np.array(contact)[:, None]
                mass = np.where(visible, reaches, 1-reaches).prod(axis=0)
                p = np.where(visible, message, .5)
                r = p.prod(axis=0)
                expected[i] += mass * r / (r + (1-p).prod(axis=0))
        np.testing.assert_allclose(orient(path, evidence), expected, atol=1e-14)
        np.testing.assert_allclose(orient(path, evidence[::-1]), expected[::-1], atol=1e-14)

    def test_limit_each_rare_marker_before_tempering(self):
        ll = np.array([[20., -20.], [20., -20.], [2., 2.]])
        blocks = np.array([6, 6, 6])
        cap = np.array([True, False, True])
        np.testing.assert_allclose(block_evidence(ll.copy(), blocks, cap, 1)[6], [5.5, -5])
        np.testing.assert_allclose(block_evidence(ll, blocks, cap, None)[6], [6, -6])


def example():
    rng = np.random.default_rng(173)
    block = np.repeat(np.arange(24), 12)
    middle = (block >= 8) & (block < 16)
    first = np.tile([0, .5, 1, 2, 4, 8, 32, 76, 96, 98, 99, 100], 24)
    n = np.full_like(block, 100)
    donors = rng.integers(0, 3, (3, len(n)))
    donors[0, middle] = 3
    donors[1, 96:108] = 3
    flank = rng.integers(0, 3, len(n))
    flank[middle] = 3
    return first, n, block, donors, flank


class PredictionTests(unittest.TestCase):
    model = FrequencyModel(error=.012, reference_error=.003, drift=.02, log_cap=1.)

    def test_fixed_fit_and_fixed_targets_are_separate(self):
        k, n, block, donors, flank = example()
        pilot = reconstruct(prepare(k, n), donors, block)
        ref = prepare(k, n, mode="extend", model=self.model)
        frozen = reconstruct(ref, donors, block, fit_mask=ref.common)
        expanded = reconstruct(ref, donors, block)
        base = pilot.predict(flank)
        again = frozen.predict(flank, target_mask=ref.common)
        np.testing.assert_array_equal(again.indices, base.indices)
        np.testing.assert_allclose(again.transmitted, base.transmitted, atol=1e-14)
        np.testing.assert_allclose(again.observed, base.observed, atol=1e-14)
        np.testing.assert_allclose(frozen.probability, pilot.probability, atol=1e-14)
        self.assertFalse(np.allclose(frozen.probability, expanded.probability))
        projected = frozen.predict(flank)
        self.assertGreater(len(projected.indices), len(base.indices))
        fixed = expanded.predict(flank, target_mask=ref.common)
        np.testing.assert_array_equal(fixed.indices, base.indices)
        self.assertFalse(np.allclose(fixed.observed[0], base.observed[0]))
        different_flank = frozen.predict(flank, flank_mask=ref.eligible)
        self.assertFalse(np.allclose(different_flank.observed[0], projected.observed[0]))
        np.testing.assert_array_equal(different_flank.observed[-1], projected.observed[-1])
        self.assertEqual(projected.coverage, (24, 80, 24))

    def test_no_leakage_and_reuse(self):
        k, n, block, donors, flank = example()
        ref = prepare(k, n, mode="integrated", model=self.model)
        fit = reconstruct(ref, donors, block)
        result = fit.predict(flank)
        self.assertEqual(result.best, 1)
        availability = np.arange(len(n)) >= 108
        subset = fit.predict(flank, available=availability)
        self.assertEqual(subset.best, result.best)
        np.testing.assert_array_equal(subset.observed, result.observed[:, availability[result.indices]])
        leaked = flank.copy()
        leaked[96] = 1  # Ineligible marker, still forbidden.
        with self.assertRaisesRegex(ValueError, "hidden"):
            fit.predict(leaked, target_mask=ref.common)
        donors[:] = 3
        block[:] = 1
        with self.assertRaises(ValueError):
            fit.probability[0, 0] = .5
        np.testing.assert_array_equal(fit.predict(flank).observed, result.observed)

    def test_support_requires_three_parts(self):
        k, n, block, donors, flank = example()
        only = np.arange(len(k)) < 96+6*12
        pilot = reconstruct(prepare(k, n), donors, block)
        short = pilot.predict(flank, available=only)
        self.assertFalse(short.supported)
        self.assertEqual(short.coverage, (24, 18, 24))
        self.assertEqual(short.observed.shape, (6, 0))
        fit = reconstruct(prepare(k, n, mode="extend", model=self.model), donors, block)
        self.assertTrue(fit.predict(flank, available=only).supported)
        for lost in (block < 8, block >= 16):
            sparse = np.where(lost, 3, flank)
            self.assertFalse(fit.predict(sparse).supported)
        empty = reconstruct(prepare(k*0, n), donors, block)
        self.assertFalse(empty.predict(flank).supported)
        np.testing.assert_allclose(empty.probability[0], PRIOR)

    def test_exact_threshold_and_tied_coverage(self):
        k, n, block, donors, flank = example()
        ref = prepare(k, n)
        donors[1:, :] = 2
        fit = reconstruct(ref, donors, block)
        rank = np.cumsum(ref.common) - 1
        mask = (rank % 24) < 20
        result = fit.predict(flank, available=mask, flank_mask=mask)
        self.assertTrue(result.supported)
        self.assertEqual(result.coverage, (20, 20, 20))
        self.assertEqual(result.best, 0)
        self.assertFalse(fit.predict(flank, available=mask, minimum=21).supported)

    def test_swap_and_allele_symmetry(self):
        k, n, block, donors, flank = example()
        ref = prepare(k, n, mode="integrated", model=self.model, include_uniform=True)
        fit = reconstruct(ref, donors, block)
        result = fit.predict(flank)
        swapped = reconstruct(ref, donors[[0, 2, 1]], block).predict(flank)
        self.assertEqual(swapped.best, 1-result.best)
        np.testing.assert_allclose(swapped.observed, result.observed, atol=1e-13)
        rev = prepare(n-k, n, mode="integrated", model=self.model, include_uniform=True)
        flipped = reconstruct(rev, np.where(donors == 3, 3, 2-donors), block)
        prediction = flipped.predict(np.where(flank == 3, 3, 2-flank))
        np.testing.assert_allclose(fit.probability, flipped.probability, atol=1e-13)
        np.testing.assert_allclose(result.observed, 1-prediction.observed, atol=1e-13)
        np.testing.assert_allclose(result.transmitted, 1-prediction.transmitted, atol=1e-13)

    def test_single_excludes_other_donor_and_direct_conditions_on_local_frequency(self):
        k, n, block, donors, flank = example()
        ref = prepare(k, n, mode="integrated", model=self.model)
        donors[1] = 3
        donors[2] = 2
        fit = reconstruct(ref, donors, block)
        result = fit.predict(flank)
        single, direct = METHODS.index("single"), METHODS.index("direct")
        np.testing.assert_allclose(result.observed[single], result.observed[METHODS.index("pool")])
        donors[1, block < 8] = 2
        changed = reconstruct(ref, donors, block).predict(flank)
        np.testing.assert_array_equal(result.observed[single], changed.observed[single])
        # Under exactly one shared copy and equal transmission odds the
        # direct update is the single-state predictive distribution.
        i = result.indices
        s = STATES.index("pb")
        tx = fit.alleles[i, s].mean(axis=1)
        other = fit.other_parent[i, s]
        e = ref.error[i]
        np.testing.assert_allclose(result.transmitted[direct], tx, atol=1e-13)
        np.testing.assert_allclose(result.observed[direct], e + (1-2*e)*.5*(tx+other), atol=1e-13)
        self.assertAlmostEqual(PAIR_PRIOR.sum(), 1.)

    def test_fixed_reference_and_contradictory_draws(self):
        k, n, block, donors, flank = example()
        # A recorded draw can contradict a fixed founder allele. Its
        # probability can be smaller than the spacing of floats near 1.
        for value in (0, 1):
            model = FrequencyModel(error=1e-18, reference_error=.01,
                                   prior=Prior([value], [1]), drift=.03)
            ref = prepare(k, n, mode="integrated", model=model, include_uniform=True)
            prediction = reconstruct(ref, donors, block).predict(flank)
            self.assertTrue(prediction.supported)
            np.testing.assert_allclose(prediction.transmitted, value, atol=1e-14, rtol=0)
            np.testing.assert_allclose(prediction.observed, value or model.error, rtol=1e-14)

    def test_reject_malformed_masks_calls_and_map(self):
        k, n, block, donors, flank = example()
        ref = prepare(k, n)
        for bad in (block[::-1], block+1, block-1, block.astype(float), block[:-1]):
            with self.assertRaises(ValueError):
                reconstruct(ref, donors, bad)
        for bad in (donors.T, donors+1, donors-1, donors.astype(float)):
            with self.assertRaises(ValueError):
                reconstruct(ref, bad, block)
        fit = reconstruct(ref, donors, block)
        for mask in (np.ones_like(n), ref.common[:-1]):
            with self.assertRaises(ValueError):
                reconstruct(ref, donors, block, fit_mask=mask)
            for name in ("available", "target_mask", "flank_mask"):
                with self.assertRaises(ValueError):
                    fit.predict(flank, **{name: mask})
        with self.assertRaises(ValueError):
            fit.predict(flank, minimum=0)

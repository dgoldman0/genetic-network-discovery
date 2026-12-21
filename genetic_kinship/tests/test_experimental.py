"""Numerical controls for named pedigrees, using only artificial observations."""
from functools import lru_cache
from itertools import combinations, product
import math
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from genetic_kinship import diagnostic, markers, pathmodel
from genetic_kinship.experimental import Comparison, Pedigree, _compile

PEOPLE = tuple("ABCD")
SHARED = (("B", "A"), ("B", "C"), ("D", "C"), ("U", "A"))
BROTHERS = Pedigree("brothers", SHARED + tuple(product("GH", "DU")))
SON = Pedigree("son", SHARED + (("D", "U"),))
FATHER = Pedigree("father", SHARED + (("U", "D"),))
# B and D are first cousins and both are parents of A. C parents B.
COLLAPSE = Pedigree("collapse", tuple(product("GH", "CU")) +
                    (("C", "B"), ("U", "D"), ("B", "A"), ("D", "A")))


def data():
    return dict(people=PEOPLE, chrom=np.array([1, 1, 1, 2]), cm=np.array([0., .1, 12., 1.]),
                tv=np.array([True, False, True, True]),
                ones=np.array([10, 12, 8, 19]), zeros=np.array([15, 9, 12, 13]),
                calls=np.array([[1, 1, 0, 0], [1, 0, 1, 2], [0, 0, 0, 1], [0, 1, 1, 1]]))


def explicit_copies(history):
    """Exhaust every edge, including founder transmissions pruned in production."""
    edges = history.edges
    for bits in product((0, 1), repeat=len(edges)):
        def allele(person, copy):
            parents = [i for i, (_, child) in enumerate(edges) if child == person]
            if copy >= len(parents):
                return person, copy
            i = parents[copy]
            return allele(edges[i][0], bits[i])
        yield tuple((allele(person, 0), allele(person, 1)) for person in PEOPLE)


@lru_cache(None)
def probability(labels, calls, u, v):
    """Sum allele configurations of the distinct founder copies in this sample."""
    n = max(labels) + 1
    total = 0.
    for bits in product((0, 1), repeat=n):
        k = sum(bits)
        p = math.prod(u+.5+i for i in range(k)) * math.prod(v+.5+i for i in range(n-k))
        p /= math.prod(u+v+1+i for i in range(n))
        for label, call in zip(labels, calls, strict=True):
            p *= .995 if bits[label] == call else .005
        total += p
    return total


def enumerate_scores(history, obs):
    # Direct dense transition matrix, independent of the C++ bitwise recursion.
    copies = list(explicit_copies(history))
    n = len(copies)
    bits = len(history.edges)
    distances = np.array([[(x ^ y).bit_count() for y in range(n)] for x in range(n)])
    result = np.zeros(22)
    for j, chromosome in enumerate(obs["chrom"]):
        if not j or chromosome != obs["chrom"][j-1]:
            state = np.full(n, 1./n)
        else:
            q = (1 - math.exp(-.02*(obs["cm"][j]-obs["cm"][j-1]))) / 2
            state = state @ (q**distances * (1-q)**(bits-distances))
        observed = [i for i in range(4) if obs["calls"][j, i] < 2]
        args = (tuple(obs["calls"][j, observed]), int(obs["ones"][j]), int(obs["zeros"][j]))
        base = probability(tuple(range(len(observed))), *args)
        for i, chromosomes in enumerate(copies):
            total = 0.
            for choice in product((0, 1), repeat=len(observed)):
                selected = [chromosomes[x][b] for x, b in zip(observed, choice, strict=True)]
                labels = tuple(selected.index(x) for x in selected)
                # Consecutive indices for distinct copies.
                unique = list(dict.fromkeys(labels))
                total += probability(tuple(unique.index(x) for x in labels), *args)
            state[i] *= total / (2**len(observed) * base)
        result[chromosome-1] += math.log(state.sum())
        state /= state.sum()
    return result


class ComplexPedigrees(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.models = (BROTHERS, SON, FATHER, COLLAPSE)
        cls.comparison = Comparison(PEOPLE, cls.models)

    def test_dense_reference_missing_calls_and_chromosome_reset(self):
        obs = data()
        fits, _ = self.comparison.fit(obs)
        for h in self.models:
            np.testing.assert_allclose(fits["all"].contributions[h.name], enumerate_scores(h, obs),
                                       rtol=0, atol=1e-9, err_msg=h.name)
        self.assertEqual(fits["all"].chromosomes, (1, 2))
        for name, v in fits["all"].contributions.items():
            self.assertAlmostEqual(fits["all"].scores(omit=1)[name], v[1], places=10)

    def test_identical_pair_expectations(self):
        for h in (BROTHERS, SON, FATHER):
            copies = pathmodel.states(_compile(PEOPLE, h), 4)
            coefficients = [2*np.mean(copies[:, x, :, None] == copies[:, y, None, :])
                            for x, y in combinations(range(4), 2)]
            np.testing.assert_allclose(coefficients, [.5, .375, .25, .5, 0., .5], rtol=0, atol=1e-9)

    def test_all_simple_paths(self):
        def label(i):
            return PEOPLE[i] if i < 4 else f"P{i}"
        histories = [Pedigree(h.name, [(label(p), label(x)) for x, pp in h.pedigree for p in pp])
                     for h in pathmodel.paths(4)]
        obs = data()
        fits, _ = Comparison(PEOPLE, histories).fit(obs)
        self.assertEqual(len(histories), 12)
        with TemporaryDirectory() as tmp:
            fn = pathmodel.engine(tmp)
            for mode, idx in markers.select(obs).items():
                expected = diagnostic.likelihoods(fn, obs, obs["calls"], idx)
                actual = [fits[mode].contributions[h.name] for h in histories]
                np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-9)

    def test_unobserved_branch(self):
        obs = data()
        obs["calls"][:3, 0] = 2
        fits, _ = self.comparison.fit(obs)
        for mode, fit in fits.items():
            for h in (BROTHERS, SON, FATHER):
                self.assertAlmostEqual(fit.contributions[h.name][0],
                                       fits[mode].contributions["brothers"][0], places=10)
        obs["calls"][:, 0] = 2
        fits, _ = self.comparison.fit(obs)
        self.assertEqual(fits["all"].status, "insufficient_data")
        obs["calls"][:] = 2
        fits, _ = self.comparison.fit(obs)
        self.assertEqual(fits["tv"].retained, [])
        self.assertEqual(fits["all"].sites, 0)

    def test_repeated_evidence_and_permutation(self):
        repeated = Pedigree("brothers", BROTHERS.edges[::-1] + BROTHERS.edges)
        perm = [3, 0, 2, 1]
        people = tuple(PEOPLE[i] for i in perm)
        comp = Comparison(people, (repeated, BROTHERS))
        self.assertEqual(comp.names, ("brothers",))
        obs = data()
        with self.assertRaisesRegex(ValueError, "order"):
            comp.fit(obs)
        fits, _ = comp.fit(dict(obs, people=people, calls=obs["calls"][:, perm]))
        reference, _ = self.comparison.fit(obs)
        for mode, fit in fits.items():
            np.testing.assert_allclose(fit.contributions["brothers"], reference[mode].contributions["brothers"],
                                       rtol=0, atol=1e-9)

    def test_marker_order_changes_the_fit(self):
        obs = data()
        obs["chrom"][:] = 1
        obs["cm"][:] = [0., .05, 30., 31.]
        obs["ones"][:] = obs["zeros"][:] = 15
        obs["calls"][:] = [[0, 0, 0, 0], [0, 0, 0, 0], [0, 1, 1, 1], [0, 1, 1, 1]]
        left, _ = self.comparison.fit(obs)
        right, _ = self.comparison.fit(dict(obs, calls=obs["calls"][[0, 2, 1, 3]]))
        self.assertGreater(abs(left["all"].scores()["brothers"] - right["all"].scores()["brothers"]), 1e-8)

    def test_invalid_pedigrees(self):
        for edges in [(("A", "B"), ("B", "A")), (("A", "Z"),), (("A", "A"),),
                      (("A", "D"), ("B", "D"), ("C", "D"))]:
            with self.subTest(edges=edges), self.assertRaises(ValueError):
                Comparison(PEOPLE, [Pedigree("bad", edges)])
        chain = ["A", *map(str, range(15))]
        with self.assertRaisesRegex(ValueError, "limit"):
            Comparison(PEOPLE, [Pedigree("large", list(zip(chain[1:], chain)))])
        with self.assertRaisesRegex(ValueError, "distinct"):
            Comparison(("A", "B", "B"), [BROTHERS])
        with self.assertRaisesRegex(ValueError, "Conflicting"):
            Comparison(PEOPLE, [BROTHERS, Pedigree("brothers", ())])
        with self.assertRaisesRegex(ValueError, "Repeated"):
            Comparison(PEOPLE, [SON, Pedigree("other", SON.edges)])


if __name__ == "__main__":
    unittest.main()

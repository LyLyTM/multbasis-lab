import itertools
import random
import unittest
from collections import Counter

from multbasis.core import (
    Field, basis_coeffs, census_classes, degeneration_limits, embed3,
    gl2, has_identity, is_associative, is_commutative, limit_family_table,
    lines, mult_bases, pair_types, prod, quadratic_field_algebra,
    refined_basis_counts, transform,
)


class TestField(unittest.TestCase):
    def test_prime_and_extension_fields(self):
        for q in (2, 3, 4, 5, 7, 8, 9, 11, 13, 25):
            F = Field(q)
            for x in range(q):
                self.assertEqual(F.A(x, F.neg[x]), 0)
                if x:
                    self.assertEqual(F.M(x, F.inv[x]), 1)
            for x, y, z in itertools.product(range(q), repeat=3):
                self.assertEqual(F.M(F.M(x, y), z), F.M(x, F.M(y, z)))
                self.assertEqual(F.M(x, F.A(y, z)),
                                 F.A(F.M(x, y), F.M(x, z)))

    def test_unsupported_size(self):
        with self.assertRaises(ValueError):
            Field(6)


class TestMultBases(unittest.TestCase):
    def test_zero_algebra_every_basis(self):
        for q in (2, 3, 4, 5):
            F = Field(q)
            self.assertEqual(len(mult_bases(F, (0,) * 8)), q * (q + 1) // 2)

    def test_projection_algebras_every_basis(self):
        # x*y = phi(x) y and its transpose, in the standard basis
        for q in (3, 4, 5):
            F = Field(q)
            for c in [(0, 0, 0, 0, 1, 0, 0, 1), (0, 0, 1, 0, 0, 0, 0, 1)]:
                self.assertEqual(len(mult_bases(F, c)), q * (q + 1) // 2)

    def test_product_algebra(self):
        # F_q x F_q: e0^2 = e0, e1^2 = e1, cross products 0
        for q, expected in [(2, 3), (3, 4), (5, 4)]:
            F = Field(q)
            self.assertEqual(
                len(mult_bases(F, (1, 0, 0, 0, 0, 0, 0, 1))), expected)

    def test_quadratic_field_parity(self):
        for q, expected in [(2, 0), (3, 1), (4, 0), (5, 1), (7, 1),
                            (11, 1), (13, 1)]:
            F, c = quadratic_field_algebra(q)
            self.assertTrue(is_associative(F, c))
            self.assertTrue(has_identity(F, c))
            self.assertEqual(len(mult_bases(F, c)), expected)

    def test_mb_count_is_iso_invariant(self):
        rng = random.Random(20261225)
        for q in (3, 4):
            F = Field(q)
            GL = gl2(F)
            for _ in range(30):
                c = tuple(rng.randrange(q) for _ in range(8))
                n = len(mult_bases(F, c))
                for P in rng.sample(GL, 5):
                    self.assertEqual(len(mult_bases(F, transform(F, c, P))), n)

    def test_basis_coeffs_consistent(self):
        F = Field(5)
        c = (1, 0, 0, 0, 0, 0, 0, 1)
        for a, b in mult_bases(F, c):
            for (tgt, cf), x, y in zip(basis_coeffs(F, c, a, b),
                                       [a, a, b, b], [a, b, a, b]):
                p = prod(F, c, x, y)
                if tgt is None:
                    self.assertEqual(p, (0, 0))
                else:
                    v = a if tgt == 0 else b
                    self.assertEqual(p, tuple(F.M(cf, t) for t in v))


class TestCensus(unittest.TestCase):
    def test_census_q2(self):
        F, classes = census_classes(2)
        self.assertEqual(len(classes), 52)
        self.assertEqual(sum(osz for _, osz in classes.values()), 256)
        self.assertEqual(Counter(mb for mb, _ in classes.values()),
                         Counter({0: 19, 1: 17, 2: 12, 3: 4}))

    def test_census_q3(self):
        F, classes = census_classes(3)
        self.assertEqual(len(classes), 162)
        self.assertEqual(sum(osz for _, osz in classes.values()), 3 ** 8)
        self.assertEqual(Counter(mb for mb, _ in classes.values()),
                         Counter({0: 88, 1: 42, 2: 15, 3: 13, 4: 1, 6: 3}))

    def test_eight_associative_three_unital(self):
        for q in (2, 3):
            F, classes = census_classes(q)
            assoc = [c for c in classes if is_associative(F, c)]
            unital = [c for c in classes if has_identity(F, c)]
            self.assertEqual(len(assoc), 8)
            self.assertEqual(len(unital), 3)
            # every unital 2D algebra here is associative and commutative
            for c in unital:
                self.assertTrue(is_associative(F, c))
                self.assertTrue(is_commutative(F, c))

    def test_no_associative_mb1_over_f2(self):
        F, classes = census_classes(2)
        for c, (mb, _) in classes.items():
            if is_associative(F, c):
                self.assertNotEqual(mb, 1)


class TestPairTypes(unittest.TestCase):
    def test_pair_types_small_q(self):
        self.assertEqual(pair_types(2)["types"], 45)
        self.assertEqual(pair_types(3)["types"], 105)
        self.assertEqual(pair_types(4)["types"], 158)

    def test_patterns_always_45(self):
        for q in (2, 3, 5):
            r = pair_types(q)
            self.assertEqual(len(r["patterns"]), 45)
            self.assertEqual(sum(r["patterns"].values()), r["types"])


class TestDegeneration(unittest.TestCase):
    def test_limit_form_and_mb(self):
        # every 1-PS limit has the special form and a multiplicative basis
        for q in (2, 3):
            F, classes = census_classes(q)
            L = lines(F)
            for c in classes:
                for lim in degeneration_limits(F, c):
                    self.assertEqual(
                        lim, limit_family_table(lim[0], lim[3], lim[5]))
                    self.assertGreaterEqual(len(mult_bases(F, lim, L)), 1)

    def test_limit_family_distribution_q3(self):
        F = Field(3)
        L = lines(F)
        dist = Counter(len(mult_bases(F, limit_family_table(a, b, g), L))
                       for a, b, g in itertools.product(range(3), repeat=3))
        self.assertEqual(dist, Counter({1: 6, 2: 4, 3: 12, 6: 5}))


class TestEmbedding(unittest.TestCase):
    def test_all_mb0_over_f2_embed_in_dim3(self):
        F, classes = census_classes(2)
        mb0 = [c for c, (mb, _) in classes.items() if mb == 0]
        self.assertEqual(len(mb0), 19)
        for c in mb0:
            self.assertIsNotNone(embed3(F, c))

    def test_embedding_witness_valid(self):
        F, c = quadratic_field_algebra(2)
        self.assertEqual(len(mult_bases(F, c)), 0)
        x, y, ambient = embed3(F, c)
        # ambient products are 0 or basis vectors; homomorphism equations
        for v in ambient:
            self.assertIn(v, [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)])

        def amb(u, v):
            out = [0, 0, 0]
            for i in range(3):
                for j in range(3):
                    if u[i] and v[j]:
                        for k in range(3):
                            out[k] ^= ambient[i * 3 + j][k]
            return tuple(out)

        def img(w):
            return tuple((w[0] & x[k]) ^ (w[1] & y[k]) for k in range(3))

        for a in [(1, 0), (0, 1)]:
            for b in [(1, 0), (0, 1)]:
                self.assertEqual(amb(img(a), img(b)), img(prod(F, c, a, b)))


class TestRefinedCounts(unittest.TestCase):
    def test_q2_unit_equals_mb(self):
        F, classes = census_classes(2)
        for c, (mb, _) in classes.items():
            nz, unit = refined_basis_counts(F, c)
            self.assertEqual(unit, mb)
            self.assertLessEqual(nz, mb)

    def test_zero_algebra_refined(self):
        F = Field(3)
        nz, unit = refined_basis_counts(F, (0,) * 8)
        self.assertEqual(nz, 0)
        self.assertEqual(unit, 6)


if __name__ == "__main__":
    unittest.main()

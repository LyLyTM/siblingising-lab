import unittest
from fractions import Fraction as F

from siblingising.core import (boundary_deriv_at_1, boundary_fixed_points,
                               boundary_step, brute_partition, critical_a,
                               dp_partition, ground_states,
                               iterate_boundary, pair_exponent)


class TestPairExponent(unittest.TestCase):
    def test_values(self):
        self.assertEqual([pair_exponent(2, m) for m in range(3)],
                         [1, -1, 1])
        self.assertEqual([pair_exponent(3, m) for m in range(4)],
                         [3, -1, -1, 3])
        self.assertEqual([pair_exponent(4, m) for m in range(5)],
                         [6, 0, -2, 0, 6])


class TestDPvsBrute(unittest.TestCase):
    def test_k2(self):
        for a, b, c, t in [(2, F(1, 2), 1, 1), (F(3, 2), 2, F(3, 2), F(5, 4))]:
            z, m, _, _ = brute_partition(2, 2, a, b, c, t)
            z2, m2 = dp_partition(2, 2, a, b, c, t)
            self.assertEqual((z, m), (z2, m2))

    def test_k3(self):
        z, m, _, _ = brute_partition(3, 2, 2, F(1, 3), 2, 1)
        z2, m2 = dp_partition(3, 2, 2, F(1, 3), 2, 1)
        self.assertEqual((z, m), (z2, m2))

    def test_free_boundary_zero_field(self):
        _, m = dp_partition(2, 6, 4, 1, 1, 1)
        self.assertEqual(m, 0)


class TestBoundaryLaw(unittest.TestCase):
    def test_classic_deriv(self):
        for k in (2, 3, 4):
            for a in (F(3, 2), F(2), F(3)):
                self.assertEqual(boundary_deriv_at_1(k, a, 1, 1),
                                 F(k) * (a * a - 1) / (a * a + 1))

    def test_reciprocal_symmetry(self):
        # f(1/u) = 1/f(u) khi c = 1
        self.assertEqual(boundary_step(3, 2, F(1, 2), 1, F(3)),
                         1 / boundary_step(3, 2, F(1, 2), 1, F(1, 3)))

    def test_deriv_antisymmetry(self):
        # f'(1) tại 1/a bằng -f'(1) tại a: dải ổn định (1/a_c, a_c)
        for a in (F(2), F(3), F(5)):
            self.assertEqual(boundary_deriv_at_1(2, 1 / a, F(1, 2), 1),
                             -boundary_deriv_at_1(2, a, F(1, 2), 1))

    def test_sibling_only_no_ordering(self):
        # a = 1: f'(1) = 0 mọi b (anh em một mình không trật tự đồng nhất)
        for k in (2, 3, 4):
            for b in (F(1, 4), F(2), F(16)):
                self.assertEqual(boundary_deriv_at_1(k, 1, b, 1), 0)

    def test_ternary_k2_invisible_at_1(self):
        for c in (F(1, 2), F(2), F(4)):
            self.assertEqual(boundary_step(2, 1, 1, c, 1), 1)

    def test_ternary_k3_acts_like_field(self):
        self.assertEqual(boundary_step(3, 1, 1, 2, 1), F(76, 49))
        self.assertEqual(boundary_step(3, 1, 1, F(1, 2), 1), F(49, 76))


class TestCritical(unittest.TestCase):
    def test_classic_ac(self):
        self.assertAlmostEqual(critical_a(2, 1.0), 3 ** 0.5, places=6)
        self.assertAlmostEqual(critical_a(3, 1.0), 2 ** 0.5, places=6)

    def test_frustration_raises_ac(self):
        self.assertGreater(critical_a(2, 0.2), critical_a(2, 1.0))
        self.assertLess(critical_a(2, 4.0), critical_a(2, 1.0))

    def test_gamma_parity(self):
        for k in range(2, 10):
            gamma = critical_a(k, 0.001) * 0.001
            pred = ((k + 2) / k) ** 2 if k % 2 == 0 else (k + 3) / (k - 1)
            self.assertAlmostEqual(gamma ** 4, pred, places=4)


class TestFixedPoints(unittest.TestCase):
    def test_three_fixed_points_ordered(self):
        fps = boundary_fixed_points(2, 4, 1)
        self.assertEqual(len(fps), 3)
        self.assertEqual([s for _, s in fps], [True, False, True])

    def test_frustration_kills_order(self):
        fps = boundary_fixed_points(2, 4, 0.2)
        self.assertEqual(len(fps), 1)
        self.assertAlmostEqual(fps[0][0], 1.0, places=4)

    def test_period_two(self):
        seq = iterate_boundary(2, F(1, 5), 1, 1, F(2), 10)
        hi, lo = float(seq[-1]), float(seq[-2])
        self.assertGreater(hi, 100)
        self.assertLess(lo, 0.01)
        self.assertAlmostEqual(hi * lo, 1.0, places=2)


class TestGroundStates(unittest.TestCase):
    def test_ferro(self):
        e, n, mags = ground_states(2, 3, 1, 1, 0)
        self.assertEqual((e, n, mags), (-21, 2, {-15, 15}))

    def test_antiferro_sibling_degeneracy(self):
        e, n, _ = ground_states(2, 3, 1, -1, 0)
        self.assertEqual((e, n), (-7, 4374))

    def test_ternary_breaks_symmetry(self):
        self.assertEqual(ground_states(2, 3, 1, 0, 1)[1:], (1, {15}))
        self.assertEqual(ground_states(2, 3, 1, 0, -1)[1:], (1, {-15}))


class TestBoundaryMagnetization(unittest.TestCase):
    def test_plus_boundary_persists_ordered(self):
        _, m = dp_partition(2, 10, 2, 1, 1, 1, boundary=1)
        self.assertGreater(float(m), 0.7)

    def test_frustration_washes_out(self):
        _, m = dp_partition(2, 10, 4, F(1, 5), 1, 1, boundary=1)
        self.assertLess(float(m), 0.05)


if __name__ == "__main__":
    unittest.main()

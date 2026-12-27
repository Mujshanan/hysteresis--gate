from fractions import Fraction as F
import unittest


def history_states(E, H, Y, Q, delta):
    """Exact states after 0->Q and 0->Q->-(Q+delta)->Q."""
    p_a = (Q - Y) / H
    k_a = p_a
    p_b = (Q - Y - delta) / H
    k_b = (Q - Y + delta) / H
    return (p_a, k_a), (p_b, k_b)


def primitive_distance(delta):
    """Area of the exact triangular difference between the two play profiles."""
    return delta * delta / 4


class MaskedPeakCommonBranchTests(unittest.TestCase):
    def test_exact_rational_witness(self):
        E = H = F(10)
        Y, Q, delta = F(1), F(3, 2), F(1, 10)
        (p_a, k_a), (p_b, k_b) = history_states(E, H, Y, Q, delta)

        self.assertEqual((p_a, k_a), (F(1, 20), F(1, 20)))
        self.assertEqual((p_b, k_b), (F(1, 25), F(3, 50)))
        self.assertEqual(Y + H * k_a, F(3, 2))
        self.assertEqual(Y + H * k_b, F(8, 5))

        sigma_star = Q - delta / 2
        eps_a = sigma_star / E + p_a
        eps_b = sigma_star / E + p_b
        self.assertEqual(eps_a, F(39, 200))
        self.assertEqual(eps_b, F(37, 200))
        self.assertEqual(abs(eps_a - eps_b), F(1, 100))

        d_p = primitive_distance(delta)
        self.assertEqual(d_p, F(1, 400))
        self.assertEqual(abs(eps_a - eps_b) / d_p, F(4))

    def test_unbounded_family_ratio(self):
        E = H = F(10)
        Y, Q = F(1), F(3, 2)
        expected = [F(4), F(40), F(400), F(4000)]
        deltas = [F(1, 10), F(1, 100), F(1, 1000), F(1, 10000)]

        for delta, ratio in zip(deltas, expected):
            (p_a, _), (p_b, _) = history_states(E, H, Y, Q, delta)
            d_p = primitive_distance(delta)
            strain_gap = abs(p_a - p_b)
            self.assertEqual(strain_gap, delta / H)
            self.assertEqual(strain_gap / d_p, ratio)
            self.assertEqual(strain_gap / d_p, F(4, 1) / (H * delta))

    def test_bounded_history_variation(self):
        Q = F(3, 2)
        for delta in (F(1, 10), F(1, 100), F(1, 1000), F(1, 10000)):
            variation_b = Q + (Q + delta) + (2 * Q + delta)
            self.assertEqual(variation_b, 4 * Q + 2 * delta)
            self.assertLessEqual(variation_b, 4 * Q + F(1, 5))


if __name__ == "__main__":
    unittest.main()

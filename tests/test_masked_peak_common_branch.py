from fractions import Fraction as F
import unittest


def median3(a, b, c):
    return sorted((a, b, c))[1]


def play_profile(extrema, h):
    """Exact scalar-play state from virgin alpha=0 for a finite extrema list."""
    alpha = F(0)
    for lam in extrema:
        alpha = median3(alpha, lam - h, lam + h)
    return alpha


def stress_control_step(p, kappa, sigma, E, H, Y):
    """Exact 1D isotropic-hardening update at prescribed stress sigma.

    If the target stress lies outside the current yield radius, hardening
    expands the radius to |sigma|. Otherwise the step is elastic.
    """
    radius = Y + H * kappa
    if abs(sigma) > radius:
        dkappa = (abs(sigma) - radius) / H
        sign = F(1) if sigma > 0 else F(-1)
        p += sign * dkappa
        kappa += dkappa
    return p, kappa


def run_stress_history(extrema, E, H, Y):
    p = kappa = F(0)
    for sigma in extrema:
        p, kappa = stress_control_step(p, kappa, sigma, E, H, Y)
    return p, kappa


def primitive_distance_from_play(extrema_a, extrema_b, Q, delta):
    """Integrate the computed profile difference exactly over its breakpoints."""
    mid = Q + delta / 2
    points = (F(0), Q, mid, Q + delta)
    values = [
        play_profile(extrema_a, h) - play_profile(extrema_b, h)
        for h in points
    ]
    area = sum(
        (points[i + 1] - points[i]) * (values[i] + values[i + 1]) / 2
        for i in range(len(points) - 1)
    )
    # The profile difference is nonnegative on this interval and zero outside.
    return area


class MaskedPeakCommonBranchTests(unittest.TestCase):
    def setUp(self):
        self.E = self.H = F(10)
        self.Y = F(1)
        self.Q = F(3, 2)
        self.delta = F(1, 10)
        self.history_a = (F(0), self.Q, -self.Q, self.Q)
        self.history_b = (F(0), self.Q, -(self.Q + self.delta), self.Q)

    def test_play_median_updates_and_primitive_area(self):
        Q, d = self.Q, self.delta
        mid = Q + d / 2
        # Check the iterated median operator against the closed-form profiles
        # at rational points on every affine piece and on the common zero tail.
        sample_h = (
            F(0), Q / 2, Q, (Q + mid) / 2, mid,
            (mid + Q + d) / 2, Q + d, Q + d + 1,
        )
        for h in sample_h:
            expected_a = max(F(0), Q - h)
            if h <= mid:
                expected_b = max(F(0), Q - h) if h <= Q else F(0)
            elif h <= Q + d:
                expected_b = h - Q - d
            else:
                expected_b = F(0)
            self.assertEqual(play_profile(self.history_a, h), expected_a)
            self.assertEqual(play_profile(self.history_b, h), expected_b)

        d_p = primitive_distance_from_play(
            self.history_a, self.history_b, Q, d
        )
        self.assertEqual(d_p, d * d / 4)

    def test_stress_control_return_mapping_and_common_elastic_branch(self):
        E, H, Y, Q, d = self.E, self.H, self.Y, self.Q, self.delta
        p_a, k_a = run_stress_history(self.history_a, E, H, Y)
        p_b, k_b = run_stress_history(self.history_b, E, H, Y)

        self.assertEqual((p_a, k_a), (F(1, 20), F(1, 20)))
        self.assertEqual((p_b, k_b), (F(1, 25), F(3, 50)))
        self.assertEqual(Y + H * k_a, Q)
        self.assertEqual(Y + H * k_b, Q + d)

        sigma_star = Q - d / 2
        # Both histories unload elastically; the yield radius and internal
        # variables remain unchanged over the common future segment.
        self.assertLessEqual(abs(sigma_star), Y + H * k_a)
        self.assertLessEqual(abs(sigma_star), Y + H * k_b)
        self.assertEqual(stress_control_step(p_a, k_a, sigma_star, E, H, Y),
                         (p_a, k_a))
        self.assertEqual(stress_control_step(p_b, k_b, sigma_star, E, H, Y),
                         (p_b, k_b))

        eps_a = sigma_star / E + p_a
        eps_b = sigma_star / E + p_b
        self.assertEqual(eps_a, F(39, 200))
        self.assertEqual(eps_b, F(37, 200))
        self.assertEqual(abs(eps_a - eps_b), F(1, 100))

    def test_unbounded_family_ratio_and_bounded_path_variation(self):
        E, H, Y, Q = F(10), F(10), F(1), F(3, 2)
        deltas = (F(1, 10), F(1, 100), F(1, 1000), F(1, 10000))
        expected_ratios = (F(4), F(40), F(400), F(4000))

        for delta, ratio in zip(deltas, expected_ratios):
            history_a = (F(0), Q, -Q, Q)
            history_b = (F(0), Q, -(Q + delta), Q)
            p_a, _ = run_stress_history(history_a, E, H, Y)
            p_b, _ = run_stress_history(history_b, E, H, Y)
            d_p = primitive_distance_from_play(history_a, history_b, Q, delta)
            strain_gap = abs(p_a - p_b)
            self.assertEqual(strain_gap, delta / H)
            self.assertEqual(d_p, delta * delta / 4)
            self.assertEqual(strain_gap / d_p, ratio)
            self.assertEqual(strain_gap / d_p, F(4, 1) / (H * delta))

            variation_b = Q + (Q + delta) + (2 * Q + delta)
            self.assertEqual(variation_b, 4 * Q + 2 * delta)
            self.assertLessEqual(variation_b, 4 * Q + F(1, 5))


if __name__ == "__main__":
    unittest.main()

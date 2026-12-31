"""Regression tests for the exploratory cycle-map LP prototype."""
from __future__ import annotations

import unittest

import numpy as np

from cycle_map_synthesis import (
    AffinePhase,
    boundary_example,
    cycle_map,
    random_network_trial,
    verify_exact_upper_bound,
)


class CycleMapSynthesisTests(unittest.TestCase):
    def test_two_slip_boundary_regression(self) -> None:
        data = boundary_example()
        expected_M = np.array([[0.0, -0.5], [0.0, 0.25]])
        expected_b = np.array([-1.0, 1.5])
        np.testing.assert_allclose(data["M"], expected_M, atol=1e-12)
        np.testing.assert_allclose(data["b"], expected_b, atol=1e-12)
        np.testing.assert_allclose(data["pstar"], [-2.0, 2.0], atol=1e-12)
        self.assertAlmostEqual(float(data["rho"]), 0.25, delta=2e-5)
        self.assertAlmostEqual(float(data["Lstress"]), 1.0 / 16.0, delta=1e-12)
        self.assertAlmostEqual(float(data["result"].gamma), 0.0, delta=2e-5)
        self.assertLessEqual(float(data["result"].max_violation), 5e-7)

    def test_cycle_composition_is_left_to_right_application(self) -> None:
        first = AffinePhase(
            "first", np.array([[1.0, 1.0], [0.0, 1.0]]),
            np.array([2.0, 0.0]),
        )
        second = AffinePhase(
            "second", np.array([[2.0, 0.0], [0.0, 3.0]]),
            np.array([0.0, -1.0]),
        )
        M, b = cycle_map([first, second])
        p = np.array([1.0, 2.0])
        sequential = second.M @ (first.M @ p + first.b) + second.b
        np.testing.assert_allclose(M @ p + b, sequential, atol=1e-12)
        np.testing.assert_allclose(M, second.M @ first.M, atol=1e-12)

    def test_exact_rational_dual_upper_bound_replay(self) -> None:
        from fractions import Fraction as F

        bound = verify_exact_upper_bound(
            objective=[F(1), F(2)], constant=F(0),
            source_A=[[1, 0], [0, 1]], source_b=[2, 3],
            source_dual=[1, 2], cap=8,
        )
        self.assertEqual(bound, F(8))

        mixed = verify_exact_upper_bound(
            objective=[1, 2], constant=0,
            source_A=[[1, 0]], source_b=[3], source_dual=[0],
            fixed_A=[[0, 1]], fixed_b=[4], fixed_dual=[1],
            equality_A=[[1, 1]], equality_b=[5], equality_dual=[1],
            cap=9,
        )
        self.assertEqual(mixed, F(9))

        with self.assertRaises(ValueError):
            verify_exact_upper_bound(
                objective=[1, 2], constant=0,
                source_A=[[1, 0], [0, 1]], source_b=[2, 3],
                source_dual=[1, -1], cap=8,
            )
        with self.assertRaises(ValueError):
            verify_exact_upper_bound(
                objective=[1, 2], constant=0,
                source_A=[[1, 0], [0, 1]], source_b=[2, 3],
                source_dual=[1, 1], cap=8,
            )
        with self.assertRaises(TypeError):
            verify_exact_upper_bound(
                objective=[1.0, 2], constant=0,
                source_A=[[1, 0], [0, 1]], source_b=[2, 3],
                source_dual=[1, 2], cap=8,
            )

    def test_small_seeded_spd_cases(self) -> None:
        rng = np.random.default_rng(20261231)
        for trial in range(3):
            with self.subTest(trial=trial):
                record = random_network_trial(rng, trial)
                self.assertLess(record["rho"], 1.0)
                self.assertLess(record["rho_error"], 2e-6)
                self.assertLessEqual(record["worst_margin_bound_excess"], 3e-5)
                self.assertLessEqual(record["dual_replay_residual"], 1e-6)


if __name__ == "__main__":
    unittest.main()

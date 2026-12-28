import unittest
from unittest.mock import patch

import numpy as np

import certify_all as ca


class TestRunRangeRetryBoundary(unittest.TestCase):
    def test_shortened_final_segment_does_not_inherit_endpoint_skip(self):
        calls = []

        def fake_segment(kind, g0, g1, guess, skip_checks=()):
            calls.append((g0, g1, tuple(skip_checks)))

            if len(calls) == 1:
                return None, np.array([0.0]), None

            if len(calls) == 2:
                return (
                    {"kind": kind, "gam": [g0, g1]},
                    np.array([0.0]),
                    None,
                )

            return None, np.array([0.0]), None

        with (
            patch.object(ca, "segment", side_effect=fake_segment),
            patch.object(ca, "numeric_solve", return_value=np.array([0.0])),
        ):
            _, _, success = ca.run_range(
                kind=1,
                g_start=0.0,
                g_end=1.0,
                width=1.0,
                guess=[0.0],
                skip_last=("endpoint-check",),
            )

        self.assertFalse(success)
        self.assertGreaterEqual(len(calls), 3)
        self.assertEqual(calls[0], (0.0, 1.0, ("endpoint-check",)))
        self.assertEqual(calls[1], (0.0, 0.5, ()))

    def test_exact_preconditioner_nonsingularity(self):
        det = ca.verify_preconditioner_nonsingular([[0.5, 0.0], [0.0, 0.25]])
        self.assertNotEqual(det, 0)

        with self.assertRaises(ArithmeticError):
            ca.verify_preconditioner_nonsingular([[1, 2], [2, 4]])


if __name__ == "__main__":
    unittest.main()

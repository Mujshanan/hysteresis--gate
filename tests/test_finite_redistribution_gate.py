from fractions import Fraction as F
import unittest

from finite_redistribution_gate import (
    RawCertParams,
    eval_gate,
    primitive_spillover_bound,
    verify_exterior_invariant,
    verify_primitive_invariant,
)


def params(**overrides):
    data = dict(
        T=((F(0), F(1, 10)), (F(1, 5), F(0))),
        B=F(1, 5),
        C=F(1),
        delta=F(1, 100),
        gamma=(F(1), F(1, 10)),
        active=(True, False),
    )
    data.update(overrides)
    return RawCertParams(**data)


class FiniteRedistributionGateAdversarialTests(unittest.TestCase):
    def test_exact_amplification_and_spillover(self):
        p = params()
        self.assertEqual(p.amplification, F(5, 4))
        self.assertEqual(p.spillover_bound, F(1, 80))
        self.assertEqual(primitive_spillover_bound(p, F(1, 50)), F(1, 40))

    def test_strict_margin_boundary_abstains(self):
        p = params(gamma=(F(1), F(1, 80)))
        self.assertEqual(eval_gate(p), "ABSTAIN")

    def test_margin_strictly_above_bound_passes(self):
        self.assertEqual(eval_gate(params()), "PASS")

    def test_active_site_margin_is_not_a_gate_condition(self):
        p = params(gamma=(F(0), F(1, 10)))
        self.assertEqual(eval_gate(p), "PASS")

    def test_invalid_contraction_and_matrix_assumptions_abstain(self):
        invalid = (
            params(B=F(1)),
            params(B=F(-1, 10)),
            params(C=F(-1)),
            params(delta=F(-1)),
            params(T=((F(0), F(-1, 10)), (F(1, 5), F(0)))),
            params(T=((F(0), F(1, 4)), (F(1, 5), F(0)))),
            params(T=((F(0),), (F(1, 5), F(0)))),
            params(gamma=(F(1),), active=(True, False)),
        )
        for p in invalid:
            with self.subTest(params=p):
                self.assertEqual(eval_gate(p), "ABSTAIN")

    def test_constant_forcing_invariant_accepts_exact_rational_witness(self):
        p = params()
        self.assertTrue(
            verify_exterior_invariant(p, (F(1, 100), F(1, 100)))
        )

    def test_constant_forcing_invariant_rejects_bad_witnesses(self):
        p = params()
        self.assertFalse(verify_exterior_invariant(p, (F(1, 100),)))
        self.assertFalse(
            verify_exterior_invariant(p, (F(1, 100), F(1, 50)))
        )
        self.assertFalse(
            verify_exterior_invariant(p, (F(1, 100), F(-1, 100)))
        )

    def test_primitive_invariant_accepts_site_dependent_forcing(self):
        p = params()
        self.assertTrue(
            verify_primitive_invariant(
                p,
                (F(1, 100), F(1, 100)),
                (F(1, 100), F(1, 100)),
                F(1, 100),
            )
        )

    def test_primitive_invariant_rejects_forcing_above_global_bound(self):
        p = params()
        self.assertFalse(
            verify_primitive_invariant(
                p,
                (F(1, 100), F(1, 100)),
                (F(1, 100), F(1, 50)),
                F(1, 100),
            )
        )

    def test_primitive_invariant_rejects_bad_fixed_point_inequality(self):
        p = params()
        self.assertFalse(
            verify_primitive_invariant(
                p,
                (F(1, 100), F(1, 5)),
                (F(1, 100), F(1, 100)),
                F(1, 100),
            )
        )

    def test_primitive_invariant_enforces_strict_exterior_margin(self):
        p = params(gamma=(F(1), F(1, 80)))
        self.assertFalse(
            verify_primitive_invariant(
                p,
                (F(1, 100), F(1, 100)),
                (F(1, 100), F(1, 100)),
                F(1, 100),
            )
        )

    def test_negative_primitive_distance_is_rejected(self):
        with self.assertRaises(ValueError):
            primitive_spillover_bound(params(), F(-1, 100))


if __name__ == "__main__":
    unittest.main()

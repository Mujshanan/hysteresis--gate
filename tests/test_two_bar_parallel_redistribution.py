from fractions import Fraction as F
import unittest

from finite_redistribution_gate import RawCertParams, eval_gate, verify_exterior_invariant


def matmul2(A, B):
    return tuple(
        tuple(sum((A[i][k] * B[k][j] for k in range(2)), F(0)) for j in range(2))
        for i in range(2)
    )


class TwoBarParallelRedistributionTests(unittest.TestCase):
    def test_exact_mechanical_matrix_and_contraction(self):
        # A=(1,1), E=(10,20), H=(10,10).
        areas = (F(1), F(1))
        elastic = (F(10), F(20))
        hardening = (F(10), F(10))
        K = sum((areas[i] * elastic[i] for i in range(2)), F(0))
        weights = tuple(areas[i] * elastic[i] / K for i in range(2))
        beta = tuple(
            elastic[i] / (elastic[i] + hardening[i]) for i in range(2)
        )
        T = tuple(
            tuple(beta[i] * weights[j] for j in range(2))
            for i in range(2)
        )
        self.assertEqual(weights, (F(1, 3), F(2, 3)))
        self.assertEqual(beta, (F(1, 2), F(2, 3)))
        self.assertEqual(
            T,
            ((F(1, 6), F(1, 3)), (F(2, 9), F(4, 9))),
        )
        row_sums = tuple(sum(row, F(0)) for row in T)
        B = max(row_sums)
        self.assertEqual(row_sums, (F(1, 2), F(2, 3)))
        self.assertEqual(B, F(2, 3))
        self.assertLess(B, 1)

    def test_exact_inverse_and_neumann_bound(self):
        T = (
            (F(1, 6), F(1, 3)),
            (F(2, 9), F(4, 9)),
        )
        inverse = (
            (F(16, 7), F(6, 7)),
            (F(4, 7), F(19, 7)),
        )
        identity_minus_T = (
            (F(5, 6), F(-1, 3)),
            (F(-2, 9), F(5, 9)),
        )
        self.assertEqual(
            matmul2(identity_minus_T, inverse),
            ((F(1), F(0)), (F(0), F(1))),
        )
        self.assertEqual(
            tuple(sum(row, F(0)) for row in inverse),
            (F(22, 7), F(23, 7)),
        )
        self.assertLessEqual(F(23, 7), F(3))

    def test_mechanical_matrix_is_accepted_by_existing_gate(self):
        T = (
            (F(1, 6), F(1, 3)),
            (F(2, 9), F(4, 9)),
        )
        p = RawCertParams(
            T=T,
            B=F(2, 3),
            C=F(1),
            delta=F(1, 100),
            gamma=(F(1), F(1, 20)),
            active=(True, False),
        )
        self.assertEqual(eval_gate(p), "PASS")
        witness = (F(11, 350), F(23, 700))
        self.assertTrue(verify_exterior_invariant(p, witness))


if __name__ == "__main__":
    unittest.main()

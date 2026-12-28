from fractions import Fraction as F
import unittest


def matmul(A, B):
    n = len(A)
    return tuple(
        tuple(sum((A[i][k] * B[k][j] for k in range(n)), F(0)) for j in range(n))
        for i in range(n)
    )


def identity(n):
    return tuple(
        tuple(F(1) if i == j else F(0) for j in range(n))
        for i in range(n)
    )


class NBarParallelRedistributionTests(unittest.TestCase):
    def test_three_bar_exact_matrix_and_row_sum_contraction(self):
        # Three parallel bars: A=(1,2,1), E=(6,10,15), H=(6,15,15).
        areas = (F(1), F(2), F(1))
        elastic = (F(6), F(10), F(15))
        hardening = (F(6), F(15), F(15))
        total_stiffness = sum(
            (areas[i] * elastic[i] for i in range(3)), F(0)
        )
        weights = tuple(
            areas[i] * elastic[i] / total_stiffness for i in range(3)
        )
        beta = tuple(
            elastic[i] / (elastic[i] + hardening[i]) for i in range(3)
        )
        T = tuple(
            tuple(beta[i] * weights[j] for j in range(3))
            for i in range(3)
        )
        self.assertEqual(weights, (F(6, 41), F(20, 41), F(15, 41)))
        self.assertEqual(beta, (F(1, 2), F(2, 5), F(1, 2)))
        self.assertEqual(
            T,
            (
                (F(3, 41), F(10, 41), F(15, 82)),
                (F(12, 205), F(8, 41), F(6, 41)),
                (F(3, 41), F(10, 41), F(15, 82)),
            ),
        )
        row_sums = tuple(sum(row, F(0)) for row in T)
        self.assertEqual(row_sums, beta)
        B = max(row_sums)
        self.assertEqual(B, F(1, 2))
        self.assertLess(B, 1)

    def test_three_bar_sherman_morrison_inverse_exactly(self):
        weights = (F(6, 41), F(20, 41), F(15, 41))
        beta = (F(1, 2), F(2, 5), F(1, 2))
        T = tuple(
            tuple(beta[i] * weights[j] for j in range(3))
            for i in range(3)
        )
        # (I - beta*w^T)^-1 = I + beta*w^T/(1-w^T beta).
        dot = sum((weights[i] * beta[i] for i in range(3)), F(0))
        self.assertEqual(dot, F(1, 2))
        denom = 1 - dot
        inverse = tuple(
            tuple(
                (F(1) if i == j else F(0)) + beta[i] * weights[j] / denom
                for j in range(3)
            )
            for i in range(3)
        )
        I_minus_T = tuple(
            tuple(
                (F(1) if i == j else F(0)) - T[i][j]
                for j in range(3)
            )
            for i in range(3)
        )
        self.assertEqual(matmul(I_minus_T, inverse), identity(3))
        self.assertEqual(matmul(inverse, I_minus_T), identity(3))
        self.assertEqual(
            inverse,
            (
                (F(41, 35), F(4, 7), F(3, 7)),
                (F(24, 205), F(33, 35), F(6, 35)),
                (F(6, 35), F(4, 7), F(26, 35)),
            ),
        )

    def test_general_n_rank_one_identity_and_contraction(self):
        # Algebraic identity for arbitrary positive rational weights summing to one.
        weights = (F(1, 7), F(2, 7), F(4, 7))
        beta = (F(1, 3), F(1, 2), F(2, 3))
        self.assertEqual(sum(weights, F(0)), 1)
        T = tuple(
            tuple(beta[i] * weights[j] for j in range(3))
            for i in range(3)
        )
        B = max(sum(row, F(0)) for row in T)
        self.assertEqual(B, max(beta))
        self.assertLess(B, 1)
        dot = sum((weights[i] * beta[i] for i in range(3)), F(0))
        denom = 1 - dot
        inverse = tuple(
            tuple(
                (F(1) if i == j else F(0)) + beta[i] * weights[j] / denom
                for j in range(3)
            )
            for i in range(3)
        )
        self.assertEqual(
            matmul(
                tuple(
                    tuple((F(1) if i == j else F(0)) - T[i][j] for j in range(3))
                    for i in range(3)
                ),
                inverse,
            ),
            identity(3),
        )


if __name__ == "__main__":
    unittest.main()

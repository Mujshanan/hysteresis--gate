import unittest
from fractions import Fraction as F

from exact_event_cell import generate_event_path, verify_cell


class ExactEventCellTests(unittest.TestCase):
    def test_two_simultaneous_events_and_exact_affine_map(self):
        # s(t,p) = (2t,2t) - Qp, Q SPD.
        Q = [[F(2),F(1,2)],[F(1,2),F(2)]]
        bundle = generate_event_path(
            Q, [0,0], [2,2], [1,1], [(0,1),(1,1)], event_slack=0
        )
        self.assertEqual(bundle["event_times"], (F(1,2),F(1,2)))
        self.assertEqual(bundle["active_sets"], (0,1))
        self.assertTrue(verify_cell(bundle,[F(0),F(0)]))
        M,b = bundle["end_map"]
        self.assertEqual(len(M),2)
        self.assertEqual(len(b),2)
        self.assertTrue(all(isinstance(x,F) for row in M for x in row))
        self.assertTrue(all(isinstance(x,F) for x in b))

    def test_rejects_wrong_signed_rate(self):
        with self.assertRaisesRegex(ValueError,"nonpositive signed stress rate"):
            generate_event_path([[2]], [0], [-1], [1], [(0,1)])

    def test_rejects_singular_active_block(self):
        with self.assertRaisesRegex(ValueError,"singular Q_YY"):
            generate_event_path([[0]], [0], [1], [1], [(0,1)])

    def test_rejects_repeated_yield_coordinate(self):
        with self.assertRaisesRegex(ValueError,"distinct single-yield"):
            generate_event_path([[2]], [0], [1], [1], [(0,1),(0,1)])


if __name__ == "__main__":
    unittest.main()

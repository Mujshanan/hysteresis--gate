import unittest
from fractions import Fraction as F

from exact_event_cell import generate_event_path, verify_cell


class ExactEventCellTests(unittest.TestCase):
    def test_coupled_events_are_sequential_and_exact(self):
        # The first yield redistributes stress to coordinate 1.
        # Thus the second event occurs at 2/3, not simultaneously at 1/2.
        Q = [[F(2), F(1, 2)], [F(1, 2), F(2)]]
        bundle = generate_event_path(
            Q, [0, 0], [2, F(3, 2)], [1, 1], [(0, 1), (1, 1)]
        )
        self.assertEqual(tuple(t.at([F(0), F(0)]) for t in bundle["event_times"]), (F(1, 2), F(3, 4)))
        self.assertEqual(bundle["active_sets"], (0, 1))
        self.assertTrue(verify_cell(bundle, [F(0), F(0)]))
        M, b = bundle["end_map"]
        self.assertEqual(len(M), 2)
        self.assertEqual(len(b), 2)
        self.assertTrue(all(isinstance(x, F) for row in M for x in row))
        self.assertTrue(all(isinstance(x, F) for x in b))
        self.assertEqual(b, (F(7, 15), F(2, 15)))

    def test_uncoupled_events_are_simultaneous(self):
        bundle = generate_event_path(
            [[2, 0], [0, 2]], [0, 0], [2, 2], [1, 1], [(0, 1), (1, 1)]
        )
        self.assertEqual(tuple(t.at([F(0), F(0)]) for t in bundle["event_times"]), (F(1, 2), F(1, 2)))
        self.assertTrue(verify_cell(bundle, [F(0), F(0)]))

    def test_rejects_wrong_signed_rate(self):
        with self.assertRaisesRegex(ValueError, "nonpositive signed stress rate"):
            generate_event_path([[2]], [0], [-1], [1], [(0, 1)])

    def test_rejects_singular_active_block(self):
        with self.assertRaisesRegex(ValueError, "singular Q_YY"):
            generate_event_path([[0]], [0], [1], [1], [(0, 1)])

    def test_rejects_repeated_yield_coordinate(self):
        with self.assertRaisesRegex(ValueError, "distinct single-yield"):
            generate_event_path([[2]], [0], [1], [1], [(0, 1), (0, 1)])


if __name__ == "__main__":
    unittest.main()

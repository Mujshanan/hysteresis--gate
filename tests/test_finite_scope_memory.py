from fractions import Fraction as F
import unittest

from finite_scope_memory import InputError, Limits, Problem, Solver, WorkLimitExceeded


def triple_payload(kappa="1"):
    futures = ["m", "a", "b", "c"]
    admissible = {
        "h1": ["m", "a", "b"],
        "h2": ["m", "a", "c"],
        "h3": ["m", "b", "c"],
    }
    return {
        "history_ids": ["h1", "h2", "h3"],
        "future_ids": futures,
        "mandatory_futures": ["m"],
        "admissible": admissible,
        "responses": {h: {e: "0" for e in A} for h, A in admissible.items()},
        "future_distance": [
            ["0", "2", "2", "2"],
            ["2", "0", "1", "1"],
            ["2", "1", "0", "1"],
            ["2", "1", "1", "0"],
        ],
        "tau": "0",
        "kappa": kappa,
    }


class FiniteScopeMemoryTests(unittest.TestCase):
    def test_pairwise_feasible_but_triple_is_hyperedge(self):
        solver = Solver(Problem(triple_payload()))
        result = solver.solve()
        self.assertEqual(result["status"], "CERTIFIED")
        self.assertEqual(result["minimum_labels"], 2)
        self.assertEqual(result["fixed_length_bits"], 1)
        self.assertEqual(result["minimal_forbidden_hyperedges"], [["h1", "h2", "h3"]])
        self.assertEqual(result["scope_loss_metric"], "Hausdorff distance in the supplied future metric")
        first_block = result["blocks"][0]
        self.assertEqual(first_block["excluded_futures_by_history"], {"h1": ["b"], "h2": ["c"]})
        for pair in (("h1", "h2"), ("h1", "h3"), ("h2", "h3")):
            self.assertIsNotNone(solver.block_certificate(pair))
        self.assertIsNone(solver.block_certificate(("h1", "h2", "h3")))

    def test_larger_scope_budget_allows_single_label(self):
        result = Solver(Problem(triple_payload(kappa="2"))).solve()
        self.assertEqual(result["minimum_labels"], 1)
        self.assertEqual(result["fixed_length_bits"], 0)

    def test_fixed_mandatory_core_fast_path_matches_direct_enumeration(self):
        from itertools import combinations

        problem = Problem(triple_payload(kappa="2"))
        solver = Solver(problem)
        solver.precompute_retained_graphs()
        self.assertTrue(solver.fixed_mandatory_core_mode)
        self.assertEqual(len(solver.retained_compatibilities), 1)
        histories = problem.histories
        for size in range(1, len(histories) + 1):
            for block in combinations(histories, size):
                common = set(problem.futures)
                for history in block:
                    common.intersection_update(problem.admissible[history])
                expected = None
                if problem.mandatory <= common:
                    optional = sorted(common - problem.mandatory)
                    for retained_size in range(len(optional), -1, -1):
                        for extra in combinations(optional, retained_size):
                            retained = frozenset((*problem.mandatory, *extra))
                            scope = max(problem.scope_loss(h, retained) for h in block)
                            width = problem.response_width(block, retained)
                            if scope <= problem.kappa and width <= problem.tau:
                                expected = (scope, width)
                                break
                        if expected is not None:
                            break
                actual = solver.block_certificate(block)
                self.assertEqual(actual is None, expected is None)

    def test_fixed_core_fast_path_restores_largest_retained_set(self):
        payload = {
            "history_ids": ["h1", "h2"],
            "future_ids": ["m", "a"],
            "mandatory_futures": ["m"],
            "admissible": {"h1": ["m", "a"], "h2": ["m", "a"]},
            "responses": {"h1": {"m": "0", "a": "0"}, "h2": {"m": "0", "a": "0"}},
            "future_distance": [["0", "1"], ["1", "0"]],
            "tau": "0",
            "kappa": "1",
        }
        result = Solver(Problem(payload)).solve()
        self.assertEqual(result["minimum_labels"], 1)
        self.assertTrue(result["exact_search"]["fixed_mandatory_core_mode"])
        self.assertEqual(result["exact_search"]["retained_graphs_precomputed"], 1)
        self.assertEqual(result["blocks"][0]["retained_futures"], ["a", "m"])

    def test_single_future_greedy_matches_exact_coloring_on_seeded_cases(self):
        import random

        rng = random.Random(20270102)
        for case in range(12):
            n = 4 + (case % 3)
            histories = [f"h{i}" for i in range(n)]
            values = {h: str(rng.randint(-4, 5)) for h in histories}
            tau = str(rng.randint(0, 3))
            payload = {
                "history_ids": histories,
                "future_ids": ["q"],
                "mandatory_futures": ["q"],
                "admissible": {h: ["q"] for h in histories},
                "responses": {h: {"q": values[h]} for h in histories},
                "future_distance": [["0"]],
                "tau": tau,
                "kappa": "0",
            }
            fast = Solver(Problem(payload)).solve()
            reference = Solver(Problem(payload))
            reference.enumerate_blocks()
            forbidden = reference.minimal_forbidden_hyperedges()
            exact_minimum = None
            for color_limit in range(1, n + 1):
                if reference.color(color_limit, forbidden) is not None:
                    exact_minimum = color_limit
                    break
            self.assertEqual(fast["minimum_labels"], exact_minimum)
            self.assertTrue(fast["exact_search"]["single_future_greedy_mode"])

    def test_single_future_greedy_restores_optional_future_when_safe(self):
        payload = {
            "history_ids": ["h1", "h2"],
            "future_ids": ["m", "a"],
            "mandatory_futures": ["m"],
            "admissible": {"h1": ["m", "a"], "h2": ["m", "a"]},
            "responses": {"h1": {"m": "0", "a": "0"}, "h2": {"m": "0", "a": "0"}},
            "future_distance": [["0", "1"], ["1", "0"]],
            "tau": "0",
            "kappa": "1",
        }
        result = Solver(Problem(payload)).solve()
        self.assertTrue(result["exact_search"]["single_future_greedy_mode"])
        self.assertEqual(result["blocks"][0]["retained_futures"], ["a", "m"])

    def test_zero_scope_forces_distinct_admissibility_groups(self):
        result = Solver(Problem(triple_payload(kappa="0"))).solve()
        self.assertEqual(result["minimum_labels"], 3)

    def test_response_width_can_force_separate_labels(self):
        payload = triple_payload(kappa="2")
        payload["responses"]["h1"]["m"] = "0"
        payload["responses"]["h2"]["m"] = "2"
        payload["responses"]["h3"]["m"] = "4"
        payload["tau"] = "1"
        self.assertEqual(Solver(Problem(payload)).solve()["minimum_labels"], 3)

    def test_invalid_mandatory_future_rejected(self):
        payload = triple_payload()
        payload["admissible"]["h1"] = ["a", "b"]
        with self.assertRaises(InputError):
            Problem(payload)

    def test_invalid_triangle_inequality_rejected(self):
        payload = triple_payload()
        payload["future_distance"][0][1] = "10"
        payload["future_distance"][1][0] = "10"
        with self.assertRaises(InputError):
            Problem(payload)

    def test_float_response_rejected(self):
        payload = {
            "history_ids": ["h"], "future_ids": ["m"], "mandatory_futures": ["m"],
            "admissible": {"h": ["m"]}, "responses": {"h": {"m": 0.1}},
            "future_distance": [["0"]], "tau": "0", "kappa": "0",
        }
        with self.assertRaises(InputError):
            Problem(payload)

    def test_float_metric_and_tolerance_rejected(self):
        payload = triple_payload()
        payload["future_distance"][0][1] = 0.1
        with self.assertRaises(InputError):
            Problem(payload)
        payload = triple_payload()
        payload["tau"] = 0.1
        with self.assertRaises(InputError):
            Problem(payload)

    def test_retained_set_search_limit_abstains(self):
        with self.assertRaises(WorkLimitExceeded):
            Solver(Problem(triple_payload()), Limits(retained_candidates=1)).solve()

    def test_coloring_limit_abstains(self):
        with self.assertRaises(WorkLimitExceeded):
            Solver(Problem(triple_payload()), Limits(coloring_nodes=1)).solve()

    def test_compatibility_precompute_limit_abstains(self):
        with self.assertRaises(WorkLimitExceeded):
            Solver(Problem(triple_payload()), Limits(compatibility_checks=1)).solve()

    def test_precomputed_graphs_match_direct_retained_set_enumeration(self):
        from itertools import combinations

        problem = Problem(triple_payload())
        solver = Solver(problem)
        solver.precompute_retained_graphs()
        histories = problem.histories
        for size in range(1, len(histories) + 1):
            for block in combinations(histories, size):
                common = set(problem.futures)
                for history in block:
                    common.intersection_update(problem.admissible[history])
                expected = None
                if problem.mandatory <= common:
                    optional = sorted(common - problem.mandatory)
                    for retained_size in range(len(optional), -1, -1):
                        for extra in combinations(optional, retained_size):
                            retained = frozenset((*problem.mandatory, *extra))
                            scope = max(problem.scope_loss(h, retained) for h in block)
                            width = problem.response_width(block, retained)
                            if scope <= problem.kappa and width <= problem.tau:
                                expected = (retained, scope, width)
                                break
                        if expected is not None:
                            break
                actual = solver.block_certificate(block)
                self.assertEqual(actual is None, expected is None)
                if expected is not None:
                    self.assertEqual(frozenset(actual.retained_futures), expected[0])
                    self.assertEqual(actual.scope_loss, expected[1])
                    self.assertEqual(actual.response_width, expected[2])

    def test_exact_rational_strings_accepted(self):
        payload = {
            "history_ids": ["h1", "h2"],
            "future_ids": ["m"], "mandatory_futures": ["m"],
            "admissible": {"h1": ["m"], "h2": ["m"]},
            "responses": {"h1": {"m": "1/3"}, "h2": {"m": "1/2"}},
            "future_distance": [["0"]], "tau": "1/6", "kappa": "0",
        }
        result = Solver(Problem(payload)).solve()
        self.assertEqual(result["minimum_labels"], 1)
        self.assertEqual(result["blocks"][0]["response_width"], "1/6")


if __name__ == "__main__":
    unittest.main()

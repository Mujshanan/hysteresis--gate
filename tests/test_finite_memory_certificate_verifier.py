import copy
import json
import unittest
from pathlib import Path

from verify_finite_memory_certificate import InvalidCertificate, WorkLimitExceeded, verify


FIXTURE = Path(__file__).parents[1] / "examples" / "three_history_optimality_certificate.json"


class FiniteMemoryCertificateVerifierTests(unittest.TestCase):
    def setUp(self):
        self.payload = json.loads(FIXTURE.read_text(encoding="utf-8"))

    def test_three_history_optimality_certificate_verifies(self):
        result = verify(self.payload)
        self.assertEqual(result["status"], "VERIFIED")
        self.assertEqual(result["minimum_labels"], 2)
        self.assertEqual(result["refutation_tree_nodes"], 4)

    def test_missing_label_branch_rejected(self):
        bad = copy.deepcopy(self.payload)
        del bad["refutation_tree"]["children"]["0"]["children"]["0"]["children"]["0"]
        with self.assertRaises(InvalidCertificate):
            verify(bad)

    def test_missing_retained_set_rejection_rejected(self):
        bad = copy.deepcopy(self.payload)
        leaf = bad["refutation_tree"]["children"]["0"]["children"]["0"]["children"]["0"]
        leaf["rejections"] = []
        with self.assertRaises(InvalidCertificate):
            verify(bad)

    def test_false_scope_inequality_rejected(self):
        bad = copy.deepcopy(self.payload)
        leaf = bad["refutation_tree"]["children"]["0"]["children"]["0"]["children"]["0"]
        bad["problem"]["kappa"] = "2"
        with self.assertRaises(InvalidCertificate):
            verify(bad)

    def test_wrong_branch_order_rejected(self):
        bad = copy.deepcopy(self.payload)
        bad["refutation_tree"]["history"] = "h2"
        with self.assertRaises(InvalidCertificate):
            verify(bad)

    def test_upper_bound_partition_must_cover_histories(self):
        bad = copy.deepcopy(self.payload)
        bad["upper_bound"]["blocks"][1]["histories"] = []
        with self.assertRaises(InvalidCertificate):
            verify(bad)

    def test_one_label_base_case_needs_no_zero_label_tree(self):
        one = {
            "problem": {
                "history_ids": ["h"], "future_ids": ["m"], "mandatory_futures": ["m"],
                "admissible": {"h": ["m"]}, "responses": {"h": {"m": "0"}},
                "future_distance": [["0"]], "tau": "0", "kappa": "0"
            },
            "upper_bound": {"blocks": [{"histories": ["h"], "retained_futures": ["m"]}]}
        }
        self.assertEqual(verify(one)["minimum_labels"], 1)
        one["refutation_tree"] = {"type": "branch", "history": "h", "children": {}}
        with self.assertRaises(InvalidCertificate):
            verify(one)

    def test_tree_verification_limit_abstains(self):
        with self.assertRaises(WorkLimitExceeded):
            verify(self.payload, max_nodes=1)

    def test_work_limits_reject_bool_and_float_values(self):
        for kwargs in (
            {"max_candidates": True},
            {"max_nodes": 1.5},
            {"max_total_candidates": False},
        ):
            with self.subTest(kwargs=kwargs):
                with self.assertRaises(InvalidCertificate):
                    verify(self.payload, **kwargs)

    def test_valid_leaf_returns_verified_candidate_count(self):
        result = verify(self.payload)
        self.assertGreater(result["refutation_candidate_records"], 0)

    def test_float_rejected(self):
        bad = copy.deepcopy(self.payload)
        bad["problem"]["tau"] = 0.0
        with self.assertRaises(InvalidCertificate):
            verify(bad)


    def test_total_candidate_limit_counts_across_all_refutation_leaves(self):
        problem = {
            "history_ids": ["h1", "h2", "h3"],
            "future_ids": ["m"],
            "mandatory_futures": ["m"],
            "admissible": {h: ["m"] for h in ("h1", "h2", "h3")},
            "responses": {"h1": {"m": "0"}, "h2": {"m": "2"}, "h3": {"m": "4"}},
            "future_distance": [["0"]],
            "tau": "1",
            "kappa": "0",
        }

        def leaf(h1, h2):
            return {
                "type": "infeasible",
                "block": [h1, h2],
                "rejections": [{
                    "retained_futures": ["m"], "kind": "response",
                    "future": "m", "history_1": h1, "history_2": h2,
                }],
            }

        tree = {
            "type": "branch", "history": "h1",
            "children": {
                "0": {
                    "type": "branch", "history": "h2",
                    "children": {
                        "0": leaf("h1", "h2"),
                        "1": {
                            "type": "branch", "history": "h3",
                            "children": {"0": leaf("h1", "h3"), "1": leaf("h2", "h3")},
                        },
                    },
                },
                "1": {
                    "type": "branch", "history": "h2",
                    "children": {
                        "0": {
                            "type": "branch", "history": "h3",
                            "children": {"0": leaf("h2", "h3"), "1": leaf("h1", "h3")},
                        },
                        "1": leaf("h1", "h2"),
                    },
                },
            },
        }
        payload = {
            "problem": problem,
            "upper_bound": {"blocks": [
                {"histories": [h], "retained_futures": ["m"]}
                for h in ("h1", "h2", "h3")
            ]},
            "refutation_tree": tree,
        }
        result = verify(payload)
        self.assertEqual(result["refutation_candidate_records"], 6)
        with self.assertRaises(WorkLimitExceeded):
            verify(payload, max_total_candidates=5)



    def test_candidate_limit_is_checked_before_rejection_indexing(self):
        bad = copy.deepcopy(self.payload)
        leaf = bad["refutation_tree"]["children"]["0"]["children"]["0"]["children"]["0"]
        # Restrict to h1,h2: their common set is {m,a}, hence two candidates.
        leaf["block"] = ["h1", "h2"]
        leaf["rejections"] = [{"not": "a rejection row"}]
        with self.assertRaises(WorkLimitExceeded):
            verify(bad, max_candidates=1)

    def test_total_candidate_budget_is_checked_before_processing_leaf(self):
        bad = copy.deepcopy(self.payload)
        # Restrict to h1,h2: their common set {m,a} gives two candidates,
        # exceeding the positive aggregate budget of one before row inspection.
        leaf = bad["refutation_tree"]["children"]["0"]["children"]["0"]["children"]["0"]
        leaf["block"] = ["h1", "h2"]
        leaf["rejections"] = [{"malformed": True}]
        with self.assertRaises(WorkLimitExceeded):
            verify(bad, max_total_candidates=1)

    def test_candidate_iterator_covers_exact_power_set_without_duplicates(self):
        from verify_finite_memory_certificate import Instance

        instance = Instance(self.payload["problem"])
        block = ("h1", "h2")
        candidates = list(instance.iter_candidates(block))
        self.assertEqual(len(candidates), instance.candidate_count(block))
        self.assertEqual(len(candidates), len(set(candidates)))
        self.assertEqual(
            {frozenset(("m",)), frozenset(("m", "a"))},
            set(candidates),
        )

    def test_unhashable_mandatory_identifier_rejected_cleanly(self):
        bad = copy.deepcopy(self.payload)
        bad["problem"]["mandatory_futures"] = [["m"]]
        with self.assertRaises(InvalidCertificate):
            verify(bad)

    def test_unhashable_admissible_identifier_rejected_cleanly(self):
        bad = copy.deepcopy(self.payload)
        bad["problem"]["admissible"]["h1"] = [["m"]]
        with self.assertRaises(InvalidCertificate):
            verify(bad)

    def test_unhashable_upper_history_identifier_rejected_cleanly(self):
        bad = copy.deepcopy(self.payload)
        bad["upper_bound"]["blocks"][0]["histories"] = [["h1"], "h2"]
        with self.assertRaises(InvalidCertificate):
            verify(bad)



    def test_restricted_growth_root_does_not_branch_over_unused_labels(self):
        bad = copy.deepcopy(self.payload)
        bad["refutation_tree"]["label_symmetry"] = "restricted-growth"
        bad["refutation_tree"]["children"]["1"] = copy.deepcopy(
            bad["refutation_tree"]["children"]["0"]
        )
        with self.assertRaises(InvalidCertificate):
            verify(bad)



    def test_compact_maximal_scope_obstruction_verifies_without_subset_enumeration(self):
        compact = copy.deepcopy(self.payload)
        leaf = compact["refutation_tree"]["children"]["0"]["children"]["0"]["children"]["0"]
        leaf.pop("rejections")
        leaf["obstruction"] = {
            "kind": "maximal_scope", "history": "h1", "future": "a"
        }
        result = verify(compact, max_candidates=1, max_total_candidates=1)
        self.assertEqual(result["status"], "VERIFIED")
        self.assertEqual(result["refutation_candidate_records"], 0)

    def test_compact_maximal_scope_obstruction_rejects_false_witness(self):
        compact = copy.deepcopy(self.payload)
        leaf = compact["refutation_tree"]["children"]["0"]["children"]["0"]["children"]["0"]
        leaf.pop("rejections")
        leaf["obstruction"] = {
            "kind": "maximal_scope", "history": "h1", "future": "m"
        }
        with self.assertRaises(InvalidCertificate):
            verify(compact)

    def test_compact_mandatory_response_obstruction_verifies(self):
        compact = copy.deepcopy(self.payload)
        # Make the mandatory future response-incompatible on h1,h2.
        compact["problem"]["responses"]["h2"]["m"] = "2"
        compact["problem"]["responses"]["h3"]["m"] = "2"
        compact["problem"]["kappa"] = "2"
        # Two blocks suffice: h1 alone, and the response-compatible pair h2,h3.
        compact["upper_bound"]["blocks"] = [
            {"histories": ["h1"], "retained_futures": ["m"]},
            {"histories": ["h2", "h3"], "retained_futures": ["m"]}
        ]
        leaf = compact["refutation_tree"]["children"]["0"]["children"]["0"]["children"]["0"]
        leaf.pop("rejections")
        leaf["obstruction"] = {
            "kind": "mandatory_response", "future": "m",
            "history_1": "h1", "history_2": "h2"
        }
        result = verify(compact, max_candidates=1, max_total_candidates=1)
        self.assertEqual(result["status"], "VERIFIED")
        self.assertEqual(result["minimum_labels"], 2)
        self.assertEqual(result["refutation_candidate_records"], 0)

    def test_compact_mandatory_response_rejects_nonmandatory_future(self):
        compact = copy.deepcopy(self.payload)
        leaf = compact["refutation_tree"]["children"]["0"]["children"]["0"]["children"]["0"]
        leaf.pop("rejections")
        leaf["obstruction"] = {
            "kind": "mandatory_response", "future": "a",
            "history_1": "h1", "history_2": "h2"
        }
        with self.assertRaises(InvalidCertificate):
            verify(compact)

    def test_compact_leaf_rejects_extra_legacy_rows(self):
        compact = copy.deepcopy(self.payload)
        leaf = compact["refutation_tree"]["children"]["0"]["children"]["0"]["children"]["0"]
        leaf["obstruction"] = {
            "kind": "maximal_scope", "history": "h1", "future": "a"
        }
        with self.assertRaises(InvalidCertificate):
            verify(compact)


    def test_maximal_set_theorem_matches_exhaustive_search_on_all_fixture_blocks(self):
        from itertools import combinations
        from verify_finite_memory_certificate import Instance

        for altered in (False, True):
            raw = copy.deepcopy(self.payload["problem"])
            if altered:
                raw["responses"]["h2"]["m"] = "1"
            instance = Instance(raw)
            histories = instance.histories
            for size in range(1, len(histories) + 1):
                for block in combinations(histories, size):
                    common = set(instance.futures)
                    for h in block:
                        common.intersection_update(instance.admissible[h])
                    optional = sorted(common - set(instance.mandatory))
                    brute_feasible = False
                    for mask in range(1 << len(optional)):
                        retained = frozenset(instance.mandatory) | frozenset(
                            optional[i] for i in range(len(optional)) if (mask >> i) & 1
                        )
                        if (instance.width(block, retained) <= instance.tau
                            and all(instance.scope(h, retained) <= instance.kappa for h in block)):
                            brute_feasible = True
                            break

                    maximal = instance.maximal_retained(block)
                    canonical_feasible = (
                        set(instance.mandatory) <= maximal
                        and all(instance.scope(h, maximal) <= instance.kappa for h in block)
                    )
                    self.assertEqual(
                        canonical_feasible, brute_feasible,
                        msg=f"maximal-set mismatch for block={block}, altered={altered}",
                    )


if __name__ == "__main__":
    unittest.main()

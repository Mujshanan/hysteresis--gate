import json
import unittest
from pathlib import Path

from finite_scope_memory import Problem
from generate_finite_memory_certificate import CertificateGenerator, GenerationLimitExceeded
from verify_finite_memory_certificate import verify


FIXTURE = Path(__file__).parents[1] / "examples" / "three_history_hyperedge.json"


class FiniteMemoryCertificateGeneratorTests(unittest.TestCase):
    def setUp(self):
        self.problem = Problem.load(FIXTURE)

    def test_generated_certificate_passes_independent_verifier(self):
        generated = CertificateGenerator(self.problem).generate()
        result = verify(generated)
        self.assertEqual(result["status"], "VERIFIED")
        self.assertEqual(result["minimum_labels"], 2)
        self.assertEqual(result["refutation_tree_nodes"], 4)

    def test_generation_is_deterministic(self):
        first = CertificateGenerator(self.problem).generate()
        second = CertificateGenerator(self.problem).generate()
        self.assertEqual(first, second)

    def test_three_label_instance_builds_complete_two_label_tree(self):
        payload = json.loads(FIXTURE.read_text(encoding="utf-8"))
        payload["kappa"] = "0"
        generated = CertificateGenerator(Problem(payload)).generate()
        result = verify(generated)
        self.assertEqual(result["minimum_labels"], 3)
        self.assertGreater(result["refutation_tree_nodes"], 4)
        self.assertEqual(generated["refutation_tree"]["label_symmetry"], "restricted-growth")
        self.assertEqual(set(generated["refutation_tree"]["children"]), {"0"})

    def test_response_rejection_round_trips(self):
        payload = {
            "history_ids": ["h1", "h2"], "future_ids": ["m"],
            "mandatory_futures": ["m"],
            "admissible": {"h1": ["m"], "h2": ["m"]},
            "responses": {"h1": {"m": "0"}, "h2": {"m": "2"}},
            "future_distance": [["0"]], "tau": "1", "kappa": "0"
        }
        generated = CertificateGenerator(Problem(payload)).generate()
        result = verify(generated)
        self.assertEqual(result["minimum_labels"], 2)
        leaf = generated["refutation_tree"]["children"]["0"]["children"]["0"]
        self.assertEqual(leaf["rejections"][0]["kind"], "response")

    def test_tree_generation_limit_abstains(self):
        generator = CertificateGenerator(self.problem, max_tree_nodes=1)
        with self.assertRaises(GenerationLimitExceeded):
            generator.generate()

    def test_single_label_instance_uses_base_case(self):
        payload = {
            "history_ids": ["h"], "future_ids": ["m"], "mandatory_futures": ["m"],
            "admissible": {"h": ["m"]}, "responses": {"h": {"m": "0"}},
            "future_distance": [["0"]], "tau": "0", "kappa": "0"
        }
        generated = CertificateGenerator(Problem(payload)).generate()
        self.assertNotIn("refutation_tree", generated)
        self.assertEqual(verify(generated)["minimum_labels"], 1)


if __name__ == "__main__":
    unittest.main()

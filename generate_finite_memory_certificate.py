"""Generate portable finite-memory optimality certificates.

The optimization solver proposes an M-block upper witness and constructs a
complete (M-1)-label refutation tree. The separate verifier must be used to
check the emitted certificate; generation alone is not a proof.
"""
from __future__ import annotations

import argparse
import json
import sys
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from typing import Any

from finite_scope_memory import Problem, Solver, WorkLimitExceeded


class GenerationLimitExceeded(RuntimeError):
    pass


class CertificateGenerator:
    def __init__(
        self,
        problem: Problem,
        max_tree_nodes: int = 2_000_000,
        max_leaf_candidates: int = 1_000_000,
    ):
        if max_tree_nodes <= 0 or max_leaf_candidates <= 0:
            raise ValueError("generator limits must be positive integers")
        self.problem = problem
        self.solver = Solver(problem)
        self.max_tree_nodes = max_tree_nodes
        self.max_leaf_candidates = max_leaf_candidates
        self.nodes = 0
        self.leaf_candidates = 0

    def rejection_table(self, block: tuple[str, ...]) -> list[dict[str, Any]]:
        common = set(self.problem.futures)
        for history in block:
            common.intersection_update(self.problem.admissible[history])
        if not self.problem.mandatory <= common:
            raise AssertionError("mandatory futures are not common to an assigned block")
        optional = sorted(common - self.problem.mandatory)
        count = 1 << len(optional)
        if count > self.max_leaf_candidates:
            raise GenerationLimitExceeded("leaf retained-set family exceeds generator candidate limit")

        rows: list[dict[str, Any]] = []
        for size in range(len(optional) + 1):
            for extra in combinations(optional, size):
                retained = frozenset((*self.problem.mandatory, *extra))
                self.leaf_candidates += 1
                if self.leaf_candidates > self.max_leaf_candidates:
                    raise GenerationLimitExceeded("total leaf retained-set records exceed generator candidate limit")

                scope_failure = next(
                    (
                        history for history in block
                        if self.problem.scope_loss(history, retained) > self.problem.kappa
                    ),
                    None,
                )
                if scope_failure is not None:
                    rows.append({
                        "retained_futures": sorted(retained),
                        "kind": "scope",
                        "history": scope_failure,
                    })
                    continue

                response_failure = None
                for future in sorted(retained):
                    for i, h1 in enumerate(block):
                        for h2 in block[i + 1:]:
                            difference = abs(
                                self.problem.responses[h1][future]
                                - self.problem.responses[h2][future]
                            )
                            if difference > self.problem.tau:
                                response_failure = (future, h1, h2)
                                break
                        if response_failure is not None:
                            break
                    if response_failure is not None:
                        break

                if response_failure is None:
                    raise AssertionError(
                        "solver marked a block infeasible but a retained-set candidate has no exact rejection"
                    )
                future, h1, h2 = response_failure
                rows.append({
                    "retained_futures": sorted(retained),
                    "kind": "response",
                    "future": future,
                    "history_1": h1,
                    "history_2": h2,
                })
        return rows

    def build_tree(self, labels: int) -> dict[str, Any]:
        if labels < 1:
            raise ValueError("refutation tree needs at least one label")

        def visit(assigned: dict[str, int]) -> dict[str, Any]:
            self.nodes += 1
            if self.nodes > self.max_tree_nodes:
                raise GenerationLimitExceeded("refutation tree exceeds generator node limit")

            groups: dict[int, list[str]] = {}
            for history, label in assigned.items():
                groups.setdefault(label, []).append(history)
            for label in sorted(groups):
                block = tuple(groups[label])
                if self.solver.block_certificate(block) is None:
                    return {
                        "type": "infeasible",
                        "block": list(block),
                        "rejections": self.rejection_table(block),
                    }

            remaining = [h for h in self.problem.histories if h not in assigned]
            if not remaining:
                raise AssertionError("a feasible complete assignment exists below the claimed minimum")
            history = remaining[0]
            # Labels are interchangeable. Enumerate restricted-growth assignments:
            # introduce only the next unused label, avoiding factorially many relabelings.
            next_label = max(assigned.values(), default=-1) + 1
            children = {}
            for label in range(min(labels - 1, next_label) + 1):
                child_assignment = dict(assigned)
                child_assignment[history] = label
                children[str(label)] = visit(child_assignment)
            return {"type": "branch", "history": history, "children": children}

        root = visit({})
        root["label_symmetry"] = "restricted-growth"
        return root

    def generate(self) -> dict[str, Any]:
        solution = self.solver.solve()
        labels = solution["minimum_labels"]
        upper = {
            "blocks": [
                {
                    "histories": block["histories"],
                    "retained_futures": block["retained_futures"],
                }
                for block in solution["blocks"]
            ]
        }
        certificate: dict[str, Any] = {
            "problem": {
                "history_ids": list(self.problem.histories),
                "future_ids": list(self.problem.futures),
                "mandatory_futures": sorted(self.problem.mandatory),
                "admissible": {
                    h: sorted(self.problem.admissible[h]) for h in self.problem.histories
                },
                "responses": {
                    h: {e: str(v) for e, v in self.problem.responses[h].items()}
                    for h in self.problem.histories
                },
                "future_distance": [[str(v) for v in row] for row in self.problem.metric],
                "tau": str(self.problem.tau),
                "kappa": str(self.problem.kappa),
            },
            "upper_bound": upper,
            "generator": {
                "method": "exact finite solver plus exhaustive canonical assignment tree",
                "warning": "generator output must be checked by verify_finite_memory_certificate.py",
            },
        }
        if labels == 1:
            return certificate
        certificate["refutation_tree"] = self.build_tree(labels - 1)
        certificate["generator"]["tree_nodes"] = self.nodes
        certificate["generator"]["leaf_candidate_records"] = self.leaf_candidates
        return certificate


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("problem", help="finite problem JSON in finite_scope_memory.py input format")
    parser.add_argument("output", help="output certificate JSON path")
    parser.add_argument("--max-tree-nodes", type=int, default=2_000_000)
    parser.add_argument("--max-leaf-candidates", type=int, default=1_000_000)
    args = parser.parse_args()
    try:
        problem = Problem.load(args.problem)
        generator = CertificateGenerator(
            problem,
            max_tree_nodes=args.max_tree_nodes,
            max_leaf_candidates=args.max_leaf_candidates,
        )
        certificate = generator.generate()
        Path(args.output).write_text(json.dumps(certificate, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(json.dumps({
            "status": "GENERATED_UNVERIFIED",
            "output": args.output,
            "minimum_labels_proposed": len(certificate["upper_bound"]["blocks"]),
            "tree_nodes": generator.nodes,
            "leaf_candidate_records": generator.leaf_candidates,
            "next_step": "run verify_finite_memory_certificate.py on the output",
        }, indent=2))
        return 0
    except (OSError, ValueError, KeyError, TypeError, WorkLimitExceeded, GenerationLimitExceeded) as exc:
        print(json.dumps({"status": "ABSTAIN", "reason": str(exc)}, indent=2))
        return 2


if __name__ == "__main__":
    sys.exit(main())

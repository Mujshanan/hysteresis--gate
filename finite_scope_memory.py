"""Exact finite-state scope/response memory checker.

CERTIFIED applies only to the declared finite history/future universe. It does
not certify an unenumerated continuous domain. Inputs use exact rationals
(integers or strings such as "3/7"); search-limit exhaustion returns ABSTAIN.
"""
from __future__ import annotations

import argparse
import json
import sys
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from typing import Any

Q = Fraction


class InputError(ValueError):
    """Malformed or mathematically inconsistent input."""


class WorkLimitExceeded(RuntimeError):
    """Exact search stopped before a conclusive result."""


def rational(value: object, field: str) -> Q:
    if isinstance(value, bool) or isinstance(value, float):
        raise InputError(f"{field} must be an exact integer or rational string")
    try:
        if isinstance(value, (int, str, Fraction)):
            return Q(value)
    except (ValueError, ZeroDivisionError) as exc:
        raise InputError(f"invalid rational for {field}: {value!r}") from exc
    raise InputError(f"{field} must be an exact integer or rational string")


def qstr(value: Q) -> str:
    return str(value.numerator) if value.denominator == 1 else f"{value.numerator}/{value.denominator}"


@dataclass(frozen=True)
class Limits:
    histories: int = 18
    futures: int = 18
    retained_candidates: int = 2_000_000
    compatibility_checks: int = 10_000_000
    coloring_nodes: int = 2_000_000

    def validate(self) -> None:
        values = (self.histories, self.futures, self.retained_candidates,
                  self.compatibility_checks, self.coloring_nodes)
        if any(not isinstance(v, int) or isinstance(v, bool) or v <= 0 for v in values):
            raise InputError("all search limits must be positive integers")


@dataclass(frozen=True)
class BlockCertificate:
    histories: tuple[str, ...]
    retained_futures: tuple[str, ...]
    scope_loss: Q
    response_width: Q


@dataclass(frozen=True)
class RetainedCompatibility:
    """Eligible vertices and pairwise response conflicts for one retained set."""
    retained_futures: tuple[str, ...]
    eligible_mask: int
    conflict_masks: tuple[int, ...]
    scope_by_index: tuple[Q | None, ...]


class Problem:
    """Validated finite instance."""

    def __init__(self, payload: dict[str, Any]):
        if not isinstance(payload, dict):
            raise InputError("top-level JSON value must be an object")
        try:
            self.histories = tuple(payload["history_ids"])
            self.futures = tuple(payload["future_ids"])
            self.mandatory = frozenset(payload["mandatory_futures"])
            raw_admissible = payload["admissible"]
            raw_responses = payload["responses"]
            self.admissible = {h: frozenset(es) for h, es in raw_admissible.items()}
            self.responses = {
                h: {e: rational(v, f"responses[{h}][{e}]") for e, v in row.items()}
                for h, row in raw_responses.items()
            }
            self.metric = tuple(
                tuple(rational(v, f"future_distance[{i}][{j}]") for j, v in enumerate(row))
                for i, row in enumerate(payload["future_distance"])
            )
            self.tau = rational(payload["tau"], "tau")
            self.kappa = rational(payload["kappa"], "kappa")
        except KeyError as exc:
            raise InputError(f"missing field {exc.args[0]!r}") from exc
        except (AttributeError, TypeError) as exc:
            raise InputError("admissible/responses must be objects and lists must be iterable") from exc
        self.validate()

    @classmethod
    def load(cls, path: str | Path) -> "Problem":
        try:
            payload = json.loads(Path(path).read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            raise InputError(f"cannot read problem JSON: {exc}") from exc
        return cls(payload)

    def validate(self) -> None:
        if not self.histories or not self.futures:
            raise InputError("history and future universes must be nonempty")
        if any(not isinstance(x, str) or not x for x in (*self.histories, *self.futures)):
            raise InputError("history and future identifiers must be nonempty strings")
        if len(set(self.histories)) != len(self.histories):
            raise InputError("history_ids must be unique")
        if len(set(self.futures)) != len(self.futures):
            raise InputError("future_ids must be unique")
        if not self.mandatory or not self.mandatory <= set(self.futures):
            raise InputError("mandatory_futures must be nonempty and drawn from future_ids")
        if self.tau < 0 or self.kappa < 0:
            raise InputError("tau and kappa must be nonnegative")
        if set(self.admissible) != set(self.histories) or set(self.responses) != set(self.histories):
            raise InputError("admissible and responses must have exactly one entry per history")
        future_set = set(self.futures)
        for history in self.histories:
            admitted = self.admissible[history]
            if not self.mandatory <= admitted:
                raise InputError(f"history {history!r} does not admit every mandatory future")
            if not admitted <= future_set:
                raise InputError(f"history {history!r} admits an unknown future")
            if set(self.responses[history]) != set(admitted):
                raise InputError(f"responses for {history!r} must be supplied exactly on its admissible set")

        m = len(self.futures)
        if len(self.metric) != m or any(len(row) != m for row in self.metric):
            raise InputError("future_distance must be an m-by-m matrix in future_ids order")
        for i in range(m):
            for j in range(m):
                distance = self.metric[i][j]
                if distance < 0 or distance != self.metric[j][i]:
                    raise InputError("future_distance must be nonnegative and symmetric")
                if (i == j and distance != 0) or (i != j and distance <= 0):
                    raise InputError("future_distance must have zero diagonal and positive off-diagonal")
        for i in range(m):
            for j in range(m):
                for k in range(m):
                    if self.metric[i][k] > self.metric[i][j] + self.metric[j][k]:
                        raise InputError("future_distance violates the triangle inequality")
        self.future_index = {future: i for i, future in enumerate(self.futures)}

    def scope_loss(self, history: str, retained: frozenset[str]) -> Q:
        admitted = self.admissible[history]
        if not retained or not retained <= admitted:
            raise InputError("retained set must be nonempty and contained in every block member's admissible set")
        # Since retained is a subset of admitted, this is d_H(admitted, retained).
        return max(
            min(self.metric[self.future_index[e]][self.future_index[g]] for g in retained)
            for e in admitted
        )

    def response_width(self, histories: tuple[str, ...], retained: frozenset[str]) -> Q:
        return max(
            (
                max(self.responses[h][e] for h in histories)
                - min(self.responses[h][e] for h in histories)
                for e in retained
            ),
            default=Q(0),
        )


class Solver:
    """Exhaustive finite solver; never converts a work-limit hit into a result."""

    def __init__(self, problem: Problem, limits: Limits | None = None):
        self.problem = problem
        self.limits = limits or Limits()
        self.limits.validate()
        if len(problem.histories) > self.limits.histories:
            raise WorkLimitExceeded("history count exceeds exact-search limit")
        if len(problem.futures) > self.limits.futures:
            raise WorkLimitExceeded("future count exceeds exact-search limit")
        self.retained_tests = 0
        self.compatibility_checks = 0
        self.coloring_nodes = 0
        self.certificates: dict[frozenset[str], BlockCertificate | None] = {}
        self.feasible: dict[frozenset[str], bool] = {frozenset(): True}
        self.retained_compatibilities: list[RetainedCompatibility] = []
        self.history_index = {h: i for i, h in enumerate(self.problem.histories)}
        self.precomputed = False
        self.fixed_mandatory_core_mode = False
        self.mandatory_core_scope_upper: Q | None = None

    def precompute_retained_graphs(self) -> None:
        """Precompute eligible histories and response-conflict graphs per retained set."""
        if self.precomputed:
            return
        optional = sorted(set(self.problem.futures) - self.problem.mandatory)
        n = len(self.problem.histories)
        self.mandatory_core_scope_upper = max(
            self.problem.scope_loss(h, self.problem.mandatory) for h in self.problem.histories
        )
        self.fixed_mandatory_core_mode = self.mandatory_core_scope_upper <= self.problem.kappa

        # If the mandatory future set meets every singleton scope bound, it is a
        # universal retained core. Every larger G contains it, so response width
        # over the mandatory core is no greater than width over G. Thus all feasible
        # blocks are exactly independent sets in one fixed compatibility graph.
        candidate_subsets = [()] if self.fixed_mandatory_core_mode else [
            extra
            for size in range(len(optional), -1, -1)
            for extra in combinations(optional, size)
        ]

        for extra in candidate_subsets:
            self.retained_tests += 1
            if self.retained_tests > self.limits.retained_candidates:
                raise WorkLimitExceeded("retained-set precomputation exceeded exact-search limit")
            retained = frozenset((*self.problem.mandatory, *extra))
            eligible_mask = 0
            scopes: list[Q | None] = [None] * n
            eligible_indices: list[int] = []
            for i, history in enumerate(self.problem.histories):
                if not retained <= self.problem.admissible[history]:
                    continue
                scope = self.problem.scope_loss(history, retained)
                if scope <= self.problem.kappa:
                    eligible_mask |= 1 << i
                    scopes[i] = scope
                    eligible_indices.append(i)
            if not eligible_indices:
                continue

            conflicts = [0] * n
            for pos, i in enumerate(eligible_indices):
                h1 = self.problem.histories[i]
                for j in eligible_indices[pos + 1:]:
                    h2 = self.problem.histories[j]
                    self.compatibility_checks += 1
                    if self.compatibility_checks > self.limits.compatibility_checks:
                        raise WorkLimitExceeded(
                            "retained-set compatibility precomputation exceeded exact-search limit"
                        )
                    pair_width = max(
                        abs(self.problem.responses[h1][e] - self.problem.responses[h2][e])
                        for e in retained
                    )
                    if pair_width > self.problem.tau:
                        conflicts[i] |= 1 << j
                        conflicts[j] |= 1 << i

            self.retained_compatibilities.append(
                RetainedCompatibility(
                    tuple(sorted(retained)), eligible_mask, tuple(conflicts), tuple(scopes)
                )
            )
        self.precomputed = True

    def block_certificate(
        self, histories: tuple[str, ...] | frozenset[str]
    ) -> BlockCertificate | None:
        ordered = tuple(sorted(histories))
        key = frozenset(ordered)
        if key in self.certificates:
            return self.certificates[key]
        if not ordered:
            return None
        if not self.precomputed:
            self.precompute_retained_graphs()

        block_mask = sum(1 << self.history_index[h] for h in ordered)
        for graph in self.retained_compatibilities:
            if block_mask & graph.eligible_mask != block_mask:
                continue
            if any(graph.conflict_masks[self.history_index[h]] & block_mask for h in ordered):
                continue
            scope = max(graph.scope_by_index[self.history_index[h]] for h in ordered)
            retained = frozenset(graph.retained_futures)
            width = self.problem.response_width(ordered, retained)
            certificate = BlockCertificate(
                ordered, graph.retained_futures, scope, width
            )
            self.certificates[key] = certificate
            return certificate

        self.certificates[key] = None
        return None

    def best_retained_certificate(
        self, histories: tuple[str, ...]
    ) -> BlockCertificate:
        """Choose the largest retained set for the final output block.

        In mandatory-core mode, one graph proves minimum-label feasibility. This
        final pass restores the largest feasible retained set for each output block.
        """
        if not self.fixed_mandatory_core_mode:
            certificate = self.block_certificate(histories)
            if certificate is None:
                raise AssertionError("final colour class is not feasible")
            return certificate

        ordered = tuple(sorted(histories))
        common = set(self.problem.futures)
        for history in ordered:
            common.intersection_update(self.problem.admissible[history])
        if not self.problem.mandatory <= common:
            raise AssertionError("mandatory future missing from a final block")
        optional = sorted(common - self.problem.mandatory)
        for size in range(len(optional), -1, -1):
            for extra in combinations(optional, size):
                self.retained_tests += 1
                if self.retained_tests > self.limits.retained_candidates:
                    raise WorkLimitExceeded("final retained-set selection exceeded exact-search limit")
                retained = frozenset((*self.problem.mandatory, *extra))
                scope = max(self.problem.scope_loss(h, retained) for h in ordered)
                if scope > self.problem.kappa:
                    continue
                width = self.problem.response_width(ordered, retained)
                if width <= self.problem.tau:
                    return BlockCertificate(
                        ordered, tuple(sorted(retained)), scope, width
                    )
        raise AssertionError("mandatory-core feasibility should witness the final block")

    def enumerate_blocks(self) -> None:
        self.precompute_retained_graphs()
        ids = self.problem.histories
        self.feasible = {frozenset(): True}
        for size in range(1, len(ids) + 1):
            for combination in combinations(ids, size):
                block = frozenset(combination)
                # Feasibility is hereditary: any subset can use the same retained set.
                if size > 1 and any(
                    not self.feasible[frozenset(block - {history})] for history in block
                ):
                    self.feasible[block] = False
                    self.certificates[block] = None
                else:
                    self.feasible[block] = self.block_certificate(block) is not None

    def minimal_forbidden_hyperedges(self) -> list[tuple[str, ...]]:
        if len(self.feasible) != (1 << len(self.problem.histories)):
            self.enumerate_blocks()
        edges = [
            tuple(sorted(block))
            for block, is_feasible in self.feasible.items()
            if block
            and not is_feasible
            and all(self.feasible[frozenset(block - {h})] for h in block)
        ]
        return sorted(edges, key=lambda edge: (len(edge), edge))

    def color(self, color_limit: int, edges: list[tuple[str, ...]]) -> list[int] | None:
        histories = self.problem.histories
        incidence = {history: 0 for history in histories}
        for edge in edges:
            for history in edge:
                incidence[history] += 1
        order = sorted(histories, key=lambda history: (-incidence[history], history))
        groups: list[set[str]] = []
        colors: dict[str, int] = {}

        def visit(position: int) -> bool:
            self.coloring_nodes += 1
            if self.coloring_nodes > self.limits.coloring_nodes:
                raise WorkLimitExceeded("hypergraph coloring exceeded exact-search limit")
            if position == len(order):
                return True
            history = order[position]
            for color, group in enumerate(groups):
                candidate = frozenset((*group, history))
                if self.feasible[candidate]:
                    group.add(history)
                    colors[history] = color
                    if visit(position + 1):
                        return True
                    group.remove(history)
                    del colors[history]
            if len(groups) < color_limit:
                groups.append({history})
                colors[history] = len(groups) - 1
                if visit(position + 1):
                    return True
                groups.pop()
                del colors[history]
            return False

        return [colors[history] for history in histories] if visit(0) else None

    def single_future_greedy_solution(self) -> tuple[list[int], list[tuple[str, ...]]]:
        """Exact interval-partition solution for a fixed one-future mandatory core."""
        if not self.fixed_mandatory_core_mode or len(self.problem.mandatory) != 1:
            raise AssertionError("single-future greedy mode requires a fixed singleton mandatory core")
        future = next(iter(self.problem.mandatory))
        ordered = sorted(
            self.problem.histories,
            key=lambda h: (self.problem.responses[h][future], h),
        )
        labels_by_history: dict[str, int] = {}
        groups: list[list[str]] = []
        cursor = 0
        while cursor < len(ordered):
            start_value = self.problem.responses[ordered[cursor]][future]
            upper = start_value + self.problem.tau
            group: list[str] = []
            while cursor < len(ordered) and self.problem.responses[ordered[cursor]][future] <= upper:
                history = ordered[cursor]
                group.append(history)
                labels_by_history[history] = len(groups)
                cursor += 1
            groups.append(group)
        labeling = [labels_by_history[h] for h in self.problem.histories]

        # For one retained future, every minimal forbidden block is a pair.
        values = {h: self.problem.responses[h][future] for h in self.problem.histories}
        forbidden = []
        for i, h1 in enumerate(self.problem.histories):
            for h2 in self.problem.histories[i + 1:]:
                if abs(values[h1] - values[h2]) > self.problem.tau:
                    forbidden.append(tuple(sorted((h1, h2))))
        return labeling, sorted(forbidden)

    def solve(self) -> dict[str, Any]:
        self.precompute_retained_graphs()
        single_future_greedy_mode = (
            self.fixed_mandatory_core_mode and len(self.problem.mandatory) == 1
        )
        if single_future_greedy_mode:
            labeling, forbidden = self.single_future_greedy_solution()
            minimum_labels = max(labeling, default=0) + 1
        else:
            self.enumerate_blocks()
            forbidden = self.minimal_forbidden_hyperedges()
            labeling: list[int] | None = None
            minimum_labels = 0
            for color_limit in range(1, len(self.problem.histories) + 1):
                labeling = self.color(color_limit, forbidden)
                if labeling is not None:
                    minimum_labels = color_limit
                    break
            if labeling is None:
                raise InputError("no feasible partition; check mandatory-future assumptions")

        blocks_by_label: dict[int, list[str]] = {}
        for history, label in zip(self.problem.histories, labeling):
            blocks_by_label.setdefault(label, []).append(history)
        blocks = []
        for label, histories in sorted(blocks_by_label.items()):
            certificate = self.best_retained_certificate(tuple(histories))
            retained = frozenset(certificate.retained_futures)
            blocks.append({
                "label": label,
                "histories": list(certificate.histories),
                "retained_futures": list(certificate.retained_futures),
                "excluded_futures_by_history": {
                    history: sorted(self.problem.admissible[history] - retained)
                    for history in certificate.histories
                },
                "scope_loss_hausdorff": qstr(certificate.scope_loss),
                "response_width": qstr(certificate.response_width),
            })

        return {
            "status": "CERTIFIED",
            "domain": "declared finite history/future universe only",
            "scope_loss_metric": "Hausdorff distance in the supplied future metric",
            "excluded_future_semantics": "excluded futures are outside the retained certificate; no substitution or answer guarantee is implied",
            "minimum_labels": minimum_labels,
            "fixed_length_bits": (minimum_labels - 1).bit_length(),
            "labeling": {
                history: labeling[index] for index, history in enumerate(self.problem.histories)
            },
            "blocks": blocks,
            "minimal_forbidden_hyperedges": [list(edge) for edge in forbidden],
            "exact_search": {
                "fixed_mandatory_core_mode": self.fixed_mandatory_core_mode,
                "single_future_greedy_mode": single_future_greedy_mode,
                "mandatory_core_scope_upper": qstr(self.mandatory_core_scope_upper),
                "retained_candidates_tested": self.retained_tests,
                "compatibility_checks": self.compatibility_checks,
                "retained_graphs_precomputed": len(self.retained_compatibilities),
                "coloring_nodes": self.coloring_nodes,
                "history_count": len(self.problem.histories),
                "future_count": len(self.problem.futures),
            },
            "limits": {
                "histories": self.limits.histories,
                "futures": self.limits.futures,
                "retained_candidates": self.limits.retained_candidates,
                "compatibility_checks": self.limits.compatibility_checks,
                "coloring_nodes": self.limits.coloring_nodes,
            },
        }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", help="finite problem JSON")
    parser.add_argument("--max-histories", type=int, default=18)
    parser.add_argument("--max-futures", type=int, default=18)
    parser.add_argument("--max-retained-candidates", type=int, default=2_000_000)
    parser.add_argument("--max-compatibility-checks", type=int, default=10_000_000)
    parser.add_argument("--max-coloring-nodes", type=int, default=2_000_000)
    args = parser.parse_args(argv)
    limits = Limits(
        args.max_histories,
        args.max_futures,
        args.max_retained_candidates,
        args.max_compatibility_checks,
        args.max_coloring_nodes,
    )
    try:
        result = Solver(Problem.load(args.input), limits).solve()
        print(json.dumps(result, indent=2, sort_keys=True))
        return 0
    except WorkLimitExceeded as exc:
        print(json.dumps({"status": "ABSTAIN", "reason": str(exc)}, indent=2))
        return 2
    except (InputError, TypeError, ValueError, KeyError, AttributeError) as exc:
        print(json.dumps({"status": "ABSTAIN", "reason": str(exc)}, indent=2))
        return 2


if __name__ == "__main__":
    sys.exit(main())

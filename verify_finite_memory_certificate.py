"""Independent verifier for finite safe-memory optimality certificates.

The verifier consumes an exact-rational problem instance plus:
- an M-block feasible upper-bound partition; and
- for M >= 2, a complete (M-1)-label assignment refutation tree.

It does not invoke the optimization solver or trust its hyperedges/candidate caches.
"""
from __future__ import annotations

import argparse
import json
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any


class InvalidCertificate(ValueError):
    pass


class WorkLimitExceeded(RuntimeError):
    pass


def require_positive_int(value: object, where: str) -> None:
    require(type(value) is int and value > 0, f"{where} must be a positive integer")


def q(value: object, where: str) -> Fraction:
    if isinstance(value, bool) or isinstance(value, float):
        raise InvalidCertificate(f"{where}: floats are forbidden; use integers or rational strings")
    if not isinstance(value, (int, str)):
        raise InvalidCertificate(f"{where}: expected integer or rational string")
    try:
        return Fraction(value)
    except (ValueError, ZeroDivisionError) as exc:
        raise InvalidCertificate(f"{where}: malformed rational") from exc


def require(condition: bool, message: str) -> None:
    if not condition:
        raise InvalidCertificate(message)


class Instance:
    def __init__(self, raw: dict[str, Any], max_candidates: int = 1_000_000):
        require_positive_int(max_candidates, "max_candidates")
        self.max_candidates = max_candidates
        require(isinstance(raw, dict), "problem must be an object")
        try:
            self.histories = raw["history_ids"]
            self.futures = raw["future_ids"]
            self.mandatory = raw["mandatory_futures"]
            self.admissible_raw = raw["admissible"]
            self.responses_raw = raw["responses"]
            self.metric_raw = raw["future_distance"]
            self.tau = q(raw["tau"], "tau")
            self.kappa = q(raw["kappa"], "kappa")
        except KeyError as exc:
            raise InvalidCertificate(f"missing problem field {exc.args[0]}") from exc

        require(isinstance(self.histories, list) and self.histories, "history_ids must be a nonempty list")
        require(isinstance(self.futures, list) and self.futures, "future_ids must be a nonempty list")
        require(all(isinstance(x, str) and x for x in self.histories + self.futures), "IDs must be nonempty strings")
        require(len(set(self.histories)) == len(self.histories), "duplicate history ID")
        require(len(set(self.futures)) == len(self.futures), "duplicate future ID")
        require(isinstance(self.mandatory, list) and self.mandatory, "mandatory_futures must be nonempty")
        require(all(isinstance(x, str) and x for x in self.mandatory),
                "mandatory future IDs must be nonempty strings")
        require(len(set(self.mandatory)) == len(self.mandatory), "duplicate mandatory future")
        require(set(self.mandatory) <= set(self.futures), "unknown mandatory future")
        require(self.tau >= 0 and self.kappa >= 0, "tau and kappa must be nonnegative")
        require(isinstance(self.admissible_raw, dict), "admissible must be an object")
        require(isinstance(self.responses_raw, dict), "responses must be an object")
        require(set(self.admissible_raw) == set(self.histories), "admissible keys must equal history_ids")
        require(set(self.responses_raw) == set(self.histories), "response keys must equal history_ids")

        self.admissible: dict[str, frozenset[str]] = {}
        self.responses: dict[str, dict[str, Fraction]] = {}
        for h in self.histories:
            a = self.admissible_raw[h]
            r = self.responses_raw[h]
            require(isinstance(a, list), f"admissible[{h}] must be a list")
            require(all(isinstance(e, str) and e for e in a),
                    f"admissible[{h}] must contain nonempty future IDs")
            require(len(a) == len(set(a)), f"admissible[{h}] must be duplicate-free")
            require(set(a) <= set(self.futures), f"admissible[{h}] contains unknown future")
            require(set(self.mandatory) <= set(a), f"history {h} omits a mandatory future")
            require(isinstance(r, dict) and set(r) == set(a), f"responses[{h}] must be defined exactly on admissible[{h}]")
            self.admissible[h] = frozenset(a)
            self.responses[h] = {e: q(v, f"responses[{h}][{e}]") for e, v in r.items()}

        m = len(self.futures)
        require(isinstance(self.metric_raw, list) and len(self.metric_raw) == m, "future_distance row count mismatch")
        self.metric = []
        for i, row in enumerate(self.metric_raw):
            require(isinstance(row, list) and len(row) == m, "future_distance must be square")
            self.metric.append([q(v, f"future_distance[{i}]") for v in row])
        for i in range(m):
            for j in range(m):
                d = self.metric[i][j]
                require(d >= 0, "negative future distance")
                require(d == self.metric[j][i], "future metric is not symmetric")
                require(d == 0 if i == j else d > 0, "future metric must be positive definite on IDs")
        for i in range(m):
            for j in range(m):
                for k in range(m):
                    require(self.metric[i][k] <= self.metric[i][j] + self.metric[j][k],
                            "future metric violates triangle inequality")
        self.fi = {e: i for i, e in enumerate(self.futures)}

    def scope(self, h: str, retained: frozenset[str]) -> Fraction:
        require(bool(retained) and retained <= self.admissible[h],
                "scope evaluated on empty or inadmissible retained set")
        return max(
            min(self.metric[self.fi[e]][self.fi[g]] for g in retained)
            for e in self.admissible[h]
        )

    def width(self, block: tuple[str, ...], retained: frozenset[str]) -> Fraction:
        if not retained:
            return Fraction(0)
        return max(
            max(self.responses[h][e] for h in block) - min(self.responses[h][e] for h in block)
            for e in retained
        )

    def maximal_retained(self, block: tuple[str, ...]) -> frozenset[str]:
        """Return every common-admissible future whose block response width is <= tau."""
        require(bool(block), "empty history block")
        require(all(h in self.admissible for h in block), "block contains unknown history")
        common = set(self.futures)
        for h in block:
            common.intersection_update(self.admissible[h])
        result = set()
        for e in common:
            width = max(self.responses[h][e] for h in block) - min(
                self.responses[h][e] for h in block
            )
            if width <= self.tau:
                result.add(e)
        return frozenset(result)

    def maximal_scope(self, history: str, retained: frozenset[str]) -> tuple[Fraction, str | None]:
        """Return maximal-set scope loss and one exact farthest witness future."""
        require(bool(retained) and retained <= self.admissible[history],
                "maximal scope evaluated on empty or inadmissible retained set")
        worst = Fraction(-1)
        witness = None
        for e in self.admissible[history]:
            distance = min(self.metric[self.fi[e]][self.fi[g]] for g in retained)
            if distance > worst:
                worst, witness = distance, e
        return worst, witness

    def candidate_count(self, block: tuple[str, ...]) -> int:
        common = set(self.futures)
        for h in block:
            common.intersection_update(self.admissible[h])
        require(set(self.mandatory) <= common, "block has no common mandatory future")
        optional_count = len(common - set(self.mandatory))
        count = 1 << optional_count
        if count > self.max_candidates:
            raise WorkLimitExceeded("retained-set verification exceeds candidate limit")
        return count

    def iter_candidates(self, block: tuple[str, ...]):
        """Yield every retained set without materializing the 2^r candidate family."""
        common = set(self.futures)
        for h in block:
            common.intersection_update(self.admissible[h])
        require(set(self.mandatory) <= common, "block has no common mandatory future")
        optional = sorted(common - set(self.mandatory))
        count = 1 << len(optional)
        if count > self.max_candidates:
            raise WorkLimitExceeded("retained-set verification exceeds candidate limit")
        mandatory = frozenset(self.mandatory)
        for mask in range(count):
            yield mandatory | frozenset(
                optional[i] for i in range(len(optional)) if (mask >> i) & 1
            )


def verify_block(instance: Instance, block: tuple[str, ...], retained: frozenset[str]) -> None:
    require(bool(block), "empty block")
    require(bool(retained), "empty retained future set")
    require(set(instance.mandatory) <= retained, "retained set omits mandatory future")
    for h in block:
        require(retained <= instance.admissible[h], f"retained future not admissible for {h}")
        require(instance.scope(h, retained) <= instance.kappa, f"scope budget exceeded for {h}")
    require(instance.width(block, retained) <= instance.tau, "response-width budget exceeded")


def verify_upper(instance: Instance, upper: dict[str, Any]) -> int:
    require(isinstance(upper, dict), "upper_bound must be an object")
    blocks = upper.get("blocks")
    require(isinstance(blocks, list) and blocks, "upper_bound.blocks must be nonempty")
    seen: list[str] = []
    for index, item in enumerate(blocks):
        require(isinstance(item, dict), f"upper block {index} must be an object")
        hs, gs = item.get("histories"), item.get("retained_futures")
        require(isinstance(hs, list) and hs, f"upper block {index} has no histories")
        require(isinstance(gs, list) and gs, f"upper block {index} has no retained futures")
        require(all(isinstance(h, str) and h for h in hs), f"upper block {index} history IDs must be nonempty strings")
        require(all(isinstance(g, str) and g for g in gs), f"upper block {index} future IDs must be nonempty strings")
        require(len(hs) == len(set(hs)), f"upper block {index} repeats a history")
        require(len(gs) == len(set(gs)), f"upper block {index} repeats a future")
        require(set(hs) <= set(instance.histories), f"upper block {index} contains unknown history")
        require(set(gs) <= set(instance.futures), f"upper block {index} contains unknown future")
        verify_block(instance, tuple(hs), frozenset(gs))
        seen.extend(hs)
    require(len(seen) == len(set(seen)), "upper partition repeats a history")
    require(set(seen) == set(instance.histories), "upper partition does not cover the history universe")
    return len(blocks)


def verify_leaf(
    instance: Instance,
    assigned: dict[str, int],
    leaf: dict[str, Any],
    *,
    remaining_total_candidates: int,
) -> int:
    block = leaf.get("block")
    require(isinstance(block, list) and block, "refutation leaf needs a nonempty block")
    require(all(isinstance(h, str) and h for h in block), "refutation leaf history IDs must be nonempty strings")
    require(len(block) == len(set(block)), "refutation leaf repeats a history")
    require(set(block) <= set(assigned), "leaf block contains an unassigned history")
    labels = {assigned[h] for h in block}
    require(len(labels) == 1, "leaf block is not monochromatic")
    block_tuple = tuple(block)

    # Compact v2 leaves carry one independently checkable obstruction instead
    # of a rejection record for every retained subset.
    if "obstruction" in leaf:
        require("rejections" not in leaf, "compact obstruction leaf must not also contain legacy rejections")
        obstruction = leaf["obstruction"]
        require(isinstance(obstruction, dict), "leaf obstruction must be an object")
        kind = obstruction.get("kind")
        if kind == "mandatory_response":
            require(set(obstruction) == {"kind", "future", "history_1", "history_2"},
                    "mandatory_response obstruction has unexpected or missing fields")
            e, h1, h2 = obstruction["future"], obstruction["history_1"], obstruction["history_2"]
            require(e in instance.mandatory, "mandatory_response obstruction must name a mandatory future")
            require(h1 in block and h2 in block and h1 != h2,
                    "mandatory_response obstruction histories must be distinct members of the block")
            actual = abs(instance.responses[h1][e] - instance.responses[h2][e])
            require(actual > instance.tau, "claimed mandatory response obstruction is false")
            return 0
        if kind == "maximal_scope":
            require(set(obstruction) == {"kind", "history", "future"},
                    "maximal_scope obstruction has unexpected or missing fields")
            h, e = obstruction["history"], obstruction["future"]
            require(h in block, "maximal_scope obstruction history is outside the block")
            maximal = instance.maximal_retained(block_tuple)
            require(set(instance.mandatory) <= maximal,
                    "maximal_scope obstruction invalid: a mandatory response obstruction exists")
            require(e in instance.admissible[h], "maximal_scope witness future is not admissible for its history")
            actual, witness = instance.maximal_scope(h, maximal)
            require(actual > instance.kappa, "claimed maximal-scope obstruction is false")
            require(e == witness and min(
                instance.metric[instance.fi[e]][instance.fi[g]] for g in maximal
            ) > instance.kappa, "maximal_scope future is not a verified farthest scope witness")
            return 0
        raise InvalidCertificate("obstruction kind must be 'mandatory_response' or 'maximal_scope'")

    # Legacy certificate path remains supported for reproducibility. New
    # generators should emit compact obstruction leaves.
    rows = leaf.get("rejections")
    require(isinstance(rows, list), "refutation leaf needs rejections or a compact obstruction")
    candidate_count = instance.candidate_count(block_tuple)
    if candidate_count > remaining_total_candidates:
        raise WorkLimitExceeded("total retained-set verification records exceed candidate limit")

    indexed: dict[tuple[str, ...], dict[str, Any]] = {}
    for row in rows:
        require(isinstance(row, dict), "rejection row must be an object")
        gs = row.get("retained_futures")
        require(isinstance(gs, list), "rejection retained_futures malformed")
        require(all(isinstance(g, str) and g for g in gs), "rejection future IDs must be nonempty strings")
        require(len(gs) == len(set(gs)), "rejection retained_futures contains duplicates")
        key = tuple(sorted(gs))
        require(key not in indexed, "duplicate retained-set rejection")
        indexed[key] = row

    require(len(indexed) == candidate_count,
            "leaf rejection table has the wrong number of candidate retained sets")

    for retained in instance.iter_candidates(block_tuple):
        row = indexed.get(tuple(sorted(retained)))
        require(row is not None, "leaf rejection table omits a candidate retained set")
        kind = row.get("kind")
        if kind == "scope":
            h = row.get("history")
            require(h in block, "scope rejection names history outside leaf block")
            actual = instance.scope(h, retained)
            require(actual > instance.kappa, "claimed scope rejection is false")
        elif kind == "response":
            e, h1, h2 = row.get("future"), row.get("history_1"), row.get("history_2")
            require(e in retained, "response rejection future is not retained")
            require(h1 in block and h2 in block and h1 != h2, "response rejection pair malformed")
            actual = abs(instance.responses[h1][e] - instance.responses[h2][e])
            require(actual > instance.tau, "claimed response rejection is false")
        else:
            raise InvalidCertificate("rejection kind must be 'scope' or 'response'")
    return candidate_count


def verify_tree(
    instance: Instance,
    tree: dict[str, Any],
    labels: int,
    max_nodes: int = 2_000_000,
    max_total_candidates: int = 2_000_000,
) -> tuple[int, int]:
    require_positive_int(max_nodes, "max_nodes")
    require_positive_int(max_total_candidates, "max_total_candidates")
    require(labels >= 1, "refutation tree requires at least one label")
    require(isinstance(tree, dict), "refutation_tree must be an object")
    nodes = 0
    total_candidates = 0
    expected_order = list(instance.histories)
    label_symmetry = tree.get("label_symmetry", "fully-labeled")
    require(isinstance(label_symmetry, str) and label_symmetry in {"fully-labeled", "restricted-growth"},
            "label_symmetry must be fully-labeled or restricted-growth")

    def visit(node: dict[str, Any], assigned: dict[str, int]) -> None:
        nonlocal nodes, total_candidates
        nodes += 1
        if nodes > max_nodes:
            raise WorkLimitExceeded("refutation-tree verification exceeds node limit")
        require(isinstance(node, dict), "tree node must be an object")
        kind = node.get("type")
        if kind == "infeasible":
            remaining_budget = max_total_candidates - total_candidates
            verified_here = verify_leaf(
                instance, assigned, node,
                remaining_total_candidates=remaining_budget,
            )
            total_candidates += verified_here
            return
        require(kind == "branch", "tree node type must be branch or infeasible")
        remaining = [h for h in expected_order if h not in assigned]
        require(remaining, "complete assignment cannot be an unrefuted branch node")
        history = node.get("history")
        require(history == remaining[0], "branch must assign the first unassigned history in canonical input order")
        children = node.get("children")
        require(isinstance(children, dict), "branch children must be an object")
        if label_symmetry == "restricted-growth":
            next_label = max(assigned.values(), default=-1) + 1
            child_count = min(labels - 1, next_label) + 1
        else:
            child_count = labels
        expected_keys = {str(i) for i in range(child_count)}
        require(set(children) == expected_keys,
                "branch must contain exactly the permitted canonical label choices")
        for i in range(child_count):
            child_assignment = dict(assigned)
            child_assignment[history] = i
            visit(children[str(i)], child_assignment)

    visit(tree, {})
    return nodes, total_candidates


def verify(
    payload: dict[str, Any],
    max_candidates: int = 1_000_000,
    max_nodes: int = 2_000_000,
    max_total_candidates: int = 2_000_000,
) -> dict[str, Any]:
    require(isinstance(payload, dict), "certificate must be an object")
    require_positive_int(max_candidates, "max_candidates")
    require_positive_int(max_nodes, "max_nodes")
    require_positive_int(max_total_candidates, "max_total_candidates")
    instance = Instance(payload["problem"], max_candidates=max_candidates)
    upper_labels = verify_upper(instance, payload["upper_bound"])
    require(upper_labels >= 1, "M=0 is invalid")
    if upper_labels == 1:
        require("refutation_tree" not in payload,
                "M=1 uses the nonempty-history base case; no zero-label tree is permitted")
        return {"status": "VERIFIED", "minimum_labels": 1, "upper_bound_labels": 1,
                "lower_bound": "nonempty history universe requires at least one label",
                "refutation_tree_nodes": 0}
    require("refutation_tree" in payload, "M>=2 requires a lower-bound refutation tree")
    nodes, candidate_records = verify_tree(
        instance, payload["refutation_tree"], upper_labels - 1,
        max_nodes=max_nodes, max_total_candidates=max_total_candidates,
    )
    return {"status": "VERIFIED", "minimum_labels": upper_labels,
            "upper_bound_labels": upper_labels, "lower_bound_labels": upper_labels,
            "refutation_tree_nodes": nodes, "refutation_candidate_records": candidate_records,
            "scope": "declared finite history/future universe only"}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", help="certificate JSON containing problem, upper_bound, refutation_tree")
    parser.add_argument("--max-candidates", type=int, default=1_000_000)
    parser.add_argument("--max-tree-nodes", type=int, default=2_000_000)
    parser.add_argument("--max-total-candidates", type=int, default=2_000_000)
    args = parser.parse_args()
    try:
        payload = json.loads(Path(args.certificate).read_text(encoding="utf-8"))
        if args.max_candidates <= 0 or args.max_tree_nodes <= 0 or args.max_total_candidates <= 0:
            raise InvalidCertificate("verification limits must be positive integers")
        result = verify(payload, max_candidates=args.max_candidates, max_nodes=args.max_tree_nodes,
                        max_total_candidates=args.max_total_candidates)
        print(json.dumps(result, indent=2, sort_keys=True))
        return 0
    except WorkLimitExceeded as exc:
        print(json.dumps({"status": "ABSTAIN", "reason": str(exc)}, indent=2))
        return 2
    except (OSError, json.JSONDecodeError, InvalidCertificate, KeyError, TypeError) as exc:
        print(json.dumps({"status": "REJECTED", "reason": str(exc)}, indent=2))
        return 1


if __name__ == "__main__":
    sys.exit(main())

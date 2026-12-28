"""Exact-rational finite redistribution gate.

This is an executable checker for the hypotheses and conclusion of the
finite l-infinity Neumann bound. It does not derive a mechanical
redistribution matrix or solve an equilibrium problem.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Sequence

Q = Fraction


def _is_exact_rational(value: object) -> bool:
    """Accept integers and Fractions, but never bools or inexact numerics."""
    return isinstance(value, (int, Fraction)) and not isinstance(value, bool)


@dataclass(frozen=True)
class RawCertParams:
    T: tuple[tuple[Q, ...], ...]
    B: Q
    C: Q
    delta: Q
    gamma: tuple[Q, ...]
    active: tuple[bool, ...]

    def validate(self) -> None:
        n = len(self.T)
        if n == 0:
            raise ValueError("the redistribution system must be nonempty")
        if len(self.gamma) != n or len(self.active) != n:
            raise ValueError("T, gamma, and active must have the same dimension")
        if any(len(row) != n for row in self.T):
            raise ValueError("T must be square")
        scalars = (self.B, self.C, self.delta, *self.gamma)
        entries = (x for row in self.T for x in row)
        if any(not _is_exact_rational(x) for x in scalars):
            raise ValueError("all scalar parameters and margins must be int or Fraction")
        if any(not _is_exact_rational(x) for x in entries):
            raise ValueError("all T entries must be int or Fraction")
        if any(not isinstance(x, bool) for x in self.active):
            raise ValueError("active entries must be bool")
        if self.B < 0 or self.C < 0 or self.delta < 0:
            raise ValueError("B, C, and delta must be nonnegative")
        if self.B >= 1:
            raise ValueError("B >= 1: contraction certificate unavailable")
        if any(x < 0 for row in self.T for x in row):
            raise ValueError("T must be entrywise nonnegative")
        for i, row in enumerate(self.T):
            if sum(row, Q(0)) > self.B:
                raise ValueError(f"row-sum bound violated at row {i}")

    @property
    def amplification(self) -> Q:
        self.validate()
        return Q(1) / (Q(1) - self.B)

    @property
    def spillover_bound(self) -> Q:
        self.validate()
        return self.C * self.delta * self.amplification


def primitive_spillover_bound(p: RawCertParams, dP: Q) -> Q:
    """Return C*dP/(1-B), rejecting inexact or negative inputs."""
    p.validate()
    if not _is_exact_rational(dP):
        raise ValueError("dP must be an int or Fraction")
    if dP < 0:
        raise ValueError("dP must be nonnegative")
    return p.C * dP / (Q(1) - p.B)


def eval_gate(p: RawCertParams) -> str:
    """PASS iff B<1 and every exterior margin strictly exceeds C*delta/(1-B)."""
    try:
        p.validate()
        bound = p.spillover_bound
        for i, is_active in enumerate(p.active):
            if not is_active and not (bound < p.gamma[i]):
                return "ABSTAIN"
        return "PASS"
    except (TypeError, ValueError, AttributeError):
        # Malformed runtime structures are invalid certificates too.
        return "ABSTAIN"


def _verify_exterior_invariant(
    p: RawCertParams, delta_sigma: Sequence[Q]
) -> bool:
    """Check the constant-forcing fixed-point inequality and exterior conclusion."""
    p.validate()
    n = len(p.T)
    if len(delta_sigma) != n or eval_gate(p) != "PASS":
        return False
    if any(not _is_exact_rational(x) or x < 0 for x in delta_sigma):
        return False

    forcing = p.C * p.delta
    for i in range(n):
        rhs = forcing + sum(
            (p.T[i][j] * delta_sigma[j] for j in range(n)), Q(0)
        )
        if delta_sigma[i] > rhs:
            return False

    return all(
        delta_sigma[i] < p.gamma[i]
        for i in range(n)
        if not p.active[i]
    )



def verify_exterior_invariant(
    p: RawCertParams, delta_sigma: Sequence[Q]
) -> bool:
    """Fail closed when malformed runtime input prevents verification."""
    try:
        return _verify_exterior_invariant(p, delta_sigma)
    except (TypeError, ValueError, AttributeError, IndexError):
        return False

def _verify_primitive_invariant(
    p: RawCertParams,
    delta_sigma: Sequence[Q],
    forcing: Sequence[Q],
    dP: Q,
) -> bool:
    """Check the site-dependent primitive-metric forcing theorem.

    Checks:
      0 <= forcing[i] <= C*dP;
      0 <= delta_sigma[i] <= forcing[i] + sum_j T[i][j]*delta_sigma[j];
      delta_sigma[i] < gamma[i] at every exterior site.

    The matrix and forcing bounds are assumptions supplied to this checker.
    """
    p.validate()
    n = len(p.T)
    if not _is_exact_rational(dP) or dP < 0:
        return False
    if len(delta_sigma) != n or len(forcing) != n:
        return False
    if any(not _is_exact_rational(x) or x < 0 for x in delta_sigma):
        return False
    if any(not _is_exact_rational(x) or x < 0 for x in forcing):
        return False

    bound = primitive_spillover_bound(p, dP)
    if any(x > p.C * dP for x in forcing):
        return False

    for i in range(n):
        rhs = forcing[i] + sum(
            (p.T[i][j] * delta_sigma[j] for j in range(n)), Q(0)
        )
        if delta_sigma[i] > rhs:
            return False

    return all(
        delta_sigma[i] < p.gamma[i]
        for i in range(n)
        if not p.active[i]
    ) and all(
        bound < p.gamma[i]
        for i in range(n)
        if not p.active[i]
    )



def verify_primitive_invariant(
    p: RawCertParams,
    delta_sigma: Sequence[Q],
    forcing: Sequence[Q],
    dP: Q,
) -> bool:
    """Fail closed when malformed runtime input prevents verification."""
    try:
        return _verify_primitive_invariant(p, delta_sigma, forcing, dP)
    except (TypeError, ValueError, AttributeError, IndexError):
        return False


if __name__ == "__main__":
    params = RawCertParams(
        T=(
            (Q(0), Q(1, 10), Q(0)),
            (Q(1, 5), Q(0), Q(1, 10)),
            (Q(0), Q(1, 10), Q(0)),
        ),
        B=Q(3, 10),
        C=Q(2),
        delta=Q(1, 100),
        gamma=(Q(1, 2), Q(1, 2), Q(1, 10)),
        active=(True, False, False),
    )
    increments = (Q(1, 100), Q(1, 50), Q(1, 100))
    forcing = (Q(1, 100), Q(1, 100), Q(1, 100))

    print("gate:", eval_gate(params))
    print("amplification:", params.amplification)
    print("spillover bound:", params.spillover_bound)
    print("constant-forcing invariant:",
          verify_exterior_invariant(params, increments))
    print("primitive-forcing invariant:",
          verify_primitive_invariant(params, increments, forcing, Q(1, 100)))

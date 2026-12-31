#!/usr/bin/env python3
"""LP prototype for polyhedral cycle-map synthesis.

Scope: given affine phase maps and polyhedral LP descriptions of validity /
margin regimes, synthesize phase offsets and replay floating-point LP duals.
This is an exploratory SciPy/HiGHS prototype, not an exact or interval proof.

Run:
    python cycle_map_synthesis.py
    python cycle_map_synthesis.py --random-tests 100 --seed 20261231
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass, field
from fractions import Fraction
from numbers import Integral
from typing import Iterable, Sequence

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import linprog

Array = NDArray[np.float64]


class SynthesisError(RuntimeError):
    pass


@dataclass(frozen=True)
class AffinePhase:
    name: str
    M: Array
    b: Array
    H: Array = field(default_factory=lambda: np.zeros((0, 0)))
    h: Array = field(default_factory=lambda: np.zeros(0))

    def __post_init__(self) -> None:
        n = self.M.shape[0]
        if self.M.shape != (n, n) or self.b.shape != (n,):
            raise ValueError(f"{self.name}: inconsistent affine-map dimensions")
        if self.H.size and self.H.shape[1] != n:
            raise ValueError(f"{self.name}: validity matrix has wrong width")
        if self.H.shape[0] != self.h.size:
            raise ValueError(f"{self.name}: validity RHS has wrong length")


@dataclass(frozen=True)
class MarginLP:
    """Maximize objective @ x + constant subject to source_A @ x <= d
    and fixed inequalities/equalities. Source RHS is the phase offset vector.

    For the usual case x=(p,t,p_tilde,...), source_A embeds C p <= d.
    """
    name: str
    source_A: Array
    objective: Array
    constant: float
    cap: float
    A_ub: Array = field(default_factory=lambda: np.zeros((0, 0)))
    b_ub: Array = field(default_factory=lambda: np.zeros(0))
    A_eq: Array = field(default_factory=lambda: np.zeros((0, 0)))
    b_eq: Array = field(default_factory=lambda: np.zeros(0))

    def __post_init__(self) -> None:
        nvar = self.objective.size
        if self.source_A.shape[1] != nvar:
            raise ValueError(f"{self.name}: source_A has wrong width")
        if self.A_ub.size and self.A_ub.shape[1] != nvar:
            raise ValueError(f"{self.name}: A_ub has wrong width")
        if self.A_ub.shape[0] != self.b_ub.size:
            raise ValueError(f"{self.name}: A_ub RHS mismatch")
        if self.A_eq.size and self.A_eq.shape[1] != nvar:
            raise ValueError(f"{self.name}: A_eq has wrong width")
        if self.A_eq.shape[0] != self.b_eq.size:
            raise ValueError(f"{self.name}: A_eq RHS mismatch")


@dataclass
class LPMaximum:
    value: float
    x: Array
    source_dual: Array
    fixed_dual: Array
    equality_dual: Array
    dual_bound: float
    primal_residual: float
    dual_residual: float


def _as2(a: Array, ncol: int) -> Array:
    a = np.asarray(a, dtype=float)
    if a.size == 0:
        return np.zeros((0, ncol), dtype=float)
    return a.reshape((-1, ncol))


def maximize_lp(
    objective: Array,
    constant: float,
    A_source: Array,
    d_source: Array,
    A_fixed: Array | None = None,
    b_fixed: Array | None = None,
    A_eq: Array | None = None,
    b_eq: Array | None = None,
    tol: float = 2e-7,
) -> LPMaximum:
    """Solve a maximization LP and extract a replayable floating dual.

    SciPy solves the negated minimization problem. We negate its marginals to
    obtain max-form multipliers for <= constraints and equalities.
    """
    c = np.asarray(objective, dtype=float)
    nvar = c.size
    As = _as2(np.asarray(A_source, dtype=float), nvar)
    ds = np.asarray(d_source, dtype=float)
    Af = _as2(np.zeros((0, nvar)) if A_fixed is None else np.asarray(A_fixed, dtype=float), nvar)
    bf = np.asarray(np.zeros(0) if b_fixed is None else b_fixed, dtype=float)
    Ae = _as2(np.zeros((0, nvar)) if A_eq is None else np.asarray(A_eq, dtype=float), nvar)
    be = np.asarray(np.zeros(0) if b_eq is None else b_eq, dtype=float)
    if As.shape[0] != ds.size or Af.shape[0] != bf.size or Ae.shape[0] != be.size:
        raise ValueError("LP row/RHS dimensions do not agree")
    Aub = np.vstack((As, Af))
    bub = np.concatenate((ds, bf))
    result = linprog(
        -c,
        A_ub=Aub if Aub.shape[0] else None,
        b_ub=bub if bub.size else None,
        A_eq=Ae if Ae.shape[0] else None,
        b_eq=be if be.size else None,
        bounds=[(None, None)] * nvar,
        method="highs",
    )
    if result.status == 2:
        raise SynthesisError("LP infeasible; phase region or lifted regime is empty")
    if result.status == 3:
        raise SynthesisError("LP unbounded; template does not bound the queried direction")
    if not result.success:
        raise SynthesisError(f"LP solver failed: {result.message}")

    nu = -np.asarray(result.ineqlin.marginals if Aub.shape[0] else np.zeros(0))
    y = -np.asarray(result.eqlin.marginals if Ae.shape[0] else np.zeros(0))
    ns = As.shape[0]
    lam_s, lam_f = nu[:ns], nu[ns:]
    dual_value = float(lam_s @ ds + lam_f @ bf + y @ be + constant)
    primal_value = float(-result.fun + constant)
    stationarity = Aub.T @ nu + Ae.T @ y - c
    primal_viol = 0.0
    if Aub.shape[0]:
        primal_viol = max(primal_viol, float(np.max(Aub @ result.x - bub)))
    if Ae.shape[0]:
        primal_viol = max(primal_viol, float(np.max(np.abs(Ae @ result.x - be))))
    dual_resid = max(
        float(np.max(np.maximum(-nu, 0.0))) if nu.size else 0.0,
        float(np.linalg.norm(stationarity, ord=np.inf)) if nvar else 0.0,
        abs(dual_value - primal_value),
    )
    if primal_viol > tol or dual_resid > 5e-5:
        raise SynthesisError(
            f"LP dual replay residual too large: primal={primal_viol:.3g}, dual={dual_resid:.3g}"
        )
    return LPMaximum(primal_value, np.asarray(result.x), lam_s, lam_f, y,
                     dual_value, max(primal_viol, 0.0), dual_resid)



def _exact_fraction(value: object, label: str) -> Fraction:
    """Accept only exact integer/Fraction inputs; reject floats and bools."""
    if isinstance(value, bool):
        raise TypeError(f"{label}: booleans are not rational certificate data")
    if isinstance(value, Fraction):
        return value
    if isinstance(value, Integral):
        return Fraction(int(value))
    raise TypeError(f"{label}: expected int or Fraction, got {type(value).__name__}")


def _exact_vector(values: Sequence[object] | None, label: str) -> list[Fraction]:
    if values is None:
        return []
    return [_exact_fraction(value, f"{label}[{i}]") for i, value in enumerate(values)]


def _exact_matrix(
    rows: Sequence[Sequence[object]] | None, ncol: int, label: str
) -> list[list[Fraction]]:
    if rows is None:
        return []
    result: list[list[Fraction]] = []
    for i, row in enumerate(rows):
        converted = _exact_vector(row, f"{label}[{i}]")
        if len(converted) != ncol:
            raise ValueError(f"{label}[{i}]: expected {ncol} columns, got {len(converted)}")
        result.append(converted)
    return result


def verify_exact_upper_bound(
    objective: Sequence[object],
    constant: object,
    source_A: Sequence[Sequence[object]],
    source_b: Sequence[object],
    source_dual: Sequence[object],
    cap: object,
    fixed_A: Sequence[Sequence[object]] | None = None,
    fixed_b: Sequence[object] | None = None,
    fixed_dual: Sequence[object] | None = None,
    equality_A: Sequence[Sequence[object]] | None = None,
    equality_b: Sequence[object] | None = None,
    equality_dual: Sequence[object] | None = None,
) -> Fraction:
    """Replay an exact LP dual upper-bound witness using rational arithmetic.

    The primal maximizes objective @ x + constant subject to source and fixed
    inequality rows and equality rows, with unrestricted variables. A witness
    is valid when inequality multipliers are nonnegative and the sum of the
    transposed weighted constraint rows equals the objective exactly.
    This verifies an upper bound only; it does not prove primal feasibility or
    dual optimality. Inputs must be exact ints or Fractions. Floating solver
    marginals are deliberately rejected.
    """
    c = _exact_vector(objective, "objective")
    nvar = len(c)
    c0 = _exact_fraction(constant, "constant")
    upper_cap = _exact_fraction(cap, "cap")

    As = _exact_matrix(source_A, nvar, "source_A")
    bs = _exact_vector(source_b, "source_b")
    ls = _exact_vector(source_dual, "source_dual")
    Af = _exact_matrix(fixed_A, nvar, "fixed_A")
    bf = _exact_vector(fixed_b, "fixed_b")
    lf = _exact_vector(fixed_dual, "fixed_dual")
    Ae = _exact_matrix(equality_A, nvar, "equality_A")
    be = _exact_vector(equality_b, "equality_b")
    y = _exact_vector(equality_dual, "equality_dual")

    if not (len(As) == len(bs) == len(ls)):
        raise ValueError("source constraint/multiplier dimensions disagree")
    if not (len(Af) == len(bf) == len(lf)):
        raise ValueError("fixed inequality/multiplier dimensions disagree")
    if not (len(Ae) == len(be) == len(y)):
        raise ValueError("equality constraint/multiplier dimensions disagree")
    if any(v < 0 for v in ls) or any(v < 0 for v in lf):
        raise ValueError("inequality dual multipliers must be nonnegative")

    stationarity = [
        sum((As[i][j] * ls[i] for i in range(len(As))), Fraction(0))
        + sum((Af[i][j] * lf[i] for i in range(len(Af))), Fraction(0))
        + sum((Ae[i][j] * y[i] for i in range(len(Ae))), Fraction(0))
        for j in range(nvar)
    ]
    if stationarity != c:
        raise ValueError("exact dual stationarity identity failed")

    bound = (
        c0
        + sum((ls[i] * bs[i] for i in range(len(ls))), Fraction(0))
        + sum((lf[i] * bf[i] for i in range(len(lf))), Fraction(0))
        + sum((y[i] * be[i] for i in range(len(y))), Fraction(0))
    )
    if bound > upper_cap:
        raise ValueError(f"certified dual upper bound {bound} exceeds cap {upper_cap}")
    return bound


def support(A: Array, d: Array, c: Array) -> tuple[float, Array]:
    lp = maximize_lp(c, 0.0, A, d)
    return lp.value, lp.source_dual


@dataclass
class SynthesisResult:
    offsets: Array
    gamma: float
    objective: float
    iterations: int
    max_violation: float
    certificate_count: int
    phase_widths: Array


def synthesize_phase_regions(
    C: Array,
    phases: Sequence[AffinePhase],
    initial_A: Array,
    initial_d: Array,
    initial_offsets: Array,
    margins: Sequence[Sequence[MarginLP]] | None = None,
    width_weight: float = 1e-3,
    tol: float = 2e-7,
    max_iterations: int = 30,
) -> SynthesisResult:
    """Sequential LP synthesis with fixed dual cuts.

    Phase regions use one normal pool C and phase-specific offsets d[q].
    At each iteration, primal LPs are solved at the current offsets; their
    dual multipliers are frozen to form globally valid linear master cuts.
    The master maximizes gamma - width_weight * sum(coordinate widths).
    """
    C = np.asarray(C, dtype=float)
    initial_A = np.asarray(initial_A, dtype=float)
    initial_d = np.asarray(initial_d, dtype=float)
    dcur = np.asarray(initial_offsets, dtype=float).copy()
    L, m = dcur.shape
    n = C.shape[1]
    if len(phases) != L or C.shape != (m, n):
        raise ValueError("phase/template dimensions disagree")
    if any(ph.M.shape != (n, n) for ph in phases):
        raise ValueError("phase-map dimension differs from template")
    margin_groups = list(margins or [[] for _ in range(L)])
    if len(margin_groups) != L:
        raise ValueError("one margin-program list is required per phase")
    has_margin = any(margin_groups)
    ng = L * m + (1 if has_margin else 0)
    gamma_idx = ng - 1 if has_margin else None

    # Coordinate ±e rows define the width objective and guarantee boundedness.
    plus_idx, minus_idx = [], []
    for j in range(n):
        ip = np.where(np.all(np.isclose(C, np.eye(n)[j], atol=1e-12), axis=1))[0]
        im = np.where(np.all(np.isclose(C, -np.eye(n)[j], atol=1e-12), axis=1))[0]
        if not len(ip) or not len(im):
            raise ValueError("C must contain +e_j and -e_j for every coordinate")
        plus_idx.append(int(ip[0]))
        minus_idx.append(int(im[0]))

    cuts_A: list[Array] = []
    cuts_b: list[float] = []
    cut_keys: set[tuple] = set()

    def add_cut(row: Array, rhs: float) -> None:
        scale = max(1.0, float(np.linalg.norm(row, ord=np.inf)), abs(rhs))
        key = tuple(np.round(np.r_[row / scale, rhs / scale], 10))
        if key not in cut_keys:
            cut_keys.add(key)
            cuts_A.append(row)
            cuts_b.append(float(rhs))

    # The initial containment cuts are fixed because R is fixed.
    for j in range(m):
        val, lam = support(initial_A, initial_d, C[j])
        row = np.zeros(ng)
        row[j] = -1.0  # -d[0,j] <= -support_R(C_j)
        add_cut(row, -val)

    objective = np.zeros(ng)
    for q in range(L):
        for j in range(n):
            objective[q * m + plus_idx[j]] += width_weight
            objective[q * m + minus_idx[j]] += width_weight
    if has_margin:
        objective[gamma_idx] = -1.0  # minimize negative of gamma - width penalty
    # Tiny regularizer on redundant template offsets prevents gratuitous drift.
    for idx in range(L * m):
        objective[idx] += 1e-10

    last_violation = float("inf")
    for iteration in range(1, max_iterations + 1):
        # Generate validity, map-inclusion, and margin cuts at current offsets.
        for q, ph in enumerate(phases):
            dq = dcur[q]
            if ph.H.shape[0]:
                for row_h, rhs_h in zip(ph.H, ph.h):
                    lp = maximize_lp(row_h, 0.0, C, dq)
                    row = np.zeros(ng)
                    row[q * m:(q + 1) * m] = lp.source_dual
                    add_cut(row, float(rhs_h))

            qn = (q + 1) % L
            for k, ctarget in enumerate(C):
                lp = maximize_lp(ph.M.T @ ctarget, float(ctarget @ ph.b), C, dq)
                row = np.zeros(ng)
                row[q * m:(q + 1) * m] = lp.source_dual
                row[qn * m + k] -= 1.0
                add_cut(row, float(-ctarget @ ph.b))

            for mlp in margin_groups[q]:
                lp = maximize_lp(
                    mlp.objective, mlp.constant, mlp.source_A, dq,
                    mlp.A_ub, mlp.b_ub, mlp.A_eq, mlp.b_eq,
                )
                row = np.zeros(ng)
                row[q * m:(q + 1) * m] = lp.source_dual
                row[gamma_idx] = 1.0
                fixed_const = float(lp.fixed_dual @ mlp.b_ub + lp.equality_dual @ mlp.b_eq)
                add_cut(row, float(mlp.cap - mlp.constant - fixed_const))

        master = linprog(
            objective,
            A_ub=np.asarray(cuts_A),
            b_ub=np.asarray(cuts_b),
            bounds=[(-1e5, 1e5)] * (L * m) + ([(None, None)] if has_margin else []),
            method="highs",
        )
        if not master.success:
            raise SynthesisError(f"master LP infeasible/failed: {master.message}")
        candidate = master.x[:L * m].reshape((L, m))
        gamma = float(master.x[gamma_idx]) if has_margin else 0.0

        # Re-solve all subproblems at the proposed offsets: this is the stopping test.
        violations: list[float] = []
        for q, ph in enumerate(phases):
            dq = candidate[q]
            if ph.H.shape[0]:
                for row_h, rhs_h in zip(ph.H, ph.h):
                    lpv = maximize_lp(row_h, 0.0, C, dq)
                    violations.append(lpv.value - rhs_h)
            qn = (q + 1) % L
            for k, ctarget in enumerate(C):
                lpv = maximize_lp(ph.M.T @ ctarget, float(ctarget @ ph.b), C, dq)
                violations.append(lpv.value - candidate[qn, k])
            for mlp in margin_groups[q]:
                lpv = maximize_lp(
                    mlp.objective, mlp.constant, mlp.source_A, dq,
                    mlp.A_ub, mlp.b_ub, mlp.A_eq, mlp.b_eq,
                )
                violations.append(lpv.value - (mlp.cap - gamma))
        last_violation = max(violations, default=0.0)
        dcur = candidate
        if last_violation <= tol:
            widths = np.array([
                [dcur[q, plus_idx[j]] + dcur[q, minus_idx[j]] for j in range(n)]
                for q in range(L)
            ])
            objval = gamma - width_weight * float(np.sum(widths))
            return SynthesisResult(dcur, gamma, objval, iteration,
                                   last_violation, len(cuts_A), widths)

    raise SynthesisError(
        f"cut generation did not converge in {max_iterations} iterations; "
        f"last violation={last_violation:.3g}"
    )


def cycle_map(phases: Sequence[AffinePhase]) -> tuple[Array, Array]:
    n = phases[0].M.shape[0]
    M = np.eye(n)
    b = np.zeros(n)
    for ph in phases:
        b = ph.M @ b + ph.b
        M = ph.M @ M
    return M, b


def fixed_point(M: Array, b: Array) -> Array:
    n = M.shape[0]
    try:
        pstar = np.linalg.solve(np.eye(n) - M, b)
    except np.linalg.LinAlgError as exc:
        raise SynthesisError("cycle map has no uniquely certified fixed point (I-M singular)") from exc
    residual = np.linalg.norm((np.eye(n) - M) @ pstar - b, ord=np.inf)
    if residual > 1e-8:
        raise SynthesisError(f"fixed-point residual too large: {residual:.3g}")
    return pstar


def contraction_check(C: Array, d: Array, M: Array, pstar: Array, rho: float,
                      tol: float = 1e-10) -> tuple[bool, float, list[Array]]:
    """Check F(P) subset p* + rho(P-p*) using dual LPs on z=p-p*.

    Here g = d - C p*. The affine fixed-point translation cancels, leaving
    max_{Cz<=g} C_k M z <= rho*g_k for each template facet.
    """
    g = np.asarray(d) - C @ pstar
    if np.min(g) < -tol:
        return False, float("inf"), []
    worst = -float("inf")
    duals: list[Array] = []
    for k, ck in enumerate(C):
        lp = maximize_lp(M.T @ ck, 0.0, C, g)
        violation = lp.value - rho * g[k]
        worst = max(worst, violation)
        duals.append(lp.source_dual)
    return worst <= tol, worst, duals


def find_contraction_rate(C: Array, d: Array, M: Array, pstar: Array,
                          iterations: int = 36) -> tuple[float, float]:
    ok1, v1, _ = contraction_check(C, d, M, pstar, 1.0)
    if not ok1:
        raise SynthesisError(f"cycle region is not invariant at rho=1; violation={v1:.3g}")
    ok0, _, _ = contraction_check(C, d, M, pstar, 0.0)
    if ok0:
        return 0.0, 0.0
    lo, hi = 0.0, 1.0
    for _ in range(iterations):
        mid = (lo + hi) / 2
        ok, _, _ = contraction_check(C, d, M, pstar, mid)
        if ok:
            hi = mid
        else:
            lo = mid
    # Report a deliberately enlarged solver-side rate, not the last bisection
    # point just below a numerically active boundary.
    rho_safe = min(1.0, hi + 1e-7)
    ok, violation, _ = contraction_check(C, d, M, pstar, rho_safe)
    if not ok:
        raise SynthesisError(f"bisection endpoint failed replay: {violation:.3g}")
    return rho_safe, violation


def centered_linear_radius(C: Array, d: Array, pstar: Array, g: Array) -> float:
    """Compute max_{p in P} |g.(p-p*)| using two support LPs."""
    plus, _ = support(C, d, g)
    minus, _ = support(C, d, -g)
    return max(plus - float(g @ pstar), minus + float(g @ pstar))


def boundary_example() -> dict[str, object]:
    """Reproduce the two-slip example and its exact polyhedral geometry."""
    C = np.array([
        [-1.0, 0.0], [1.0, 0.0], [0.0, 1.0], [0.0, -1.0],
        [1.0, 0.5], [-1.0, -0.5], [0.5, 1.0],
    ])
    d0 = np.array([3.0, -2.0, 2.5, -2.0, -1.0, 2.0, 1.0])
    up = AffinePhase(
        "up", np.array([[0.0, -0.5], [0.0, 1.0]]), np.array([-1.0, 0.0]),
        H=np.array([[1.0, 0.5]]), h=np.array([-1.0]),
    )
    down = AffinePhase(
        "down", np.array([[1.0, 0.0], [-0.5, 0.0]]), np.array([0.0, 1.0]),
        H=np.array([[0.0, -1.0]]), h=np.array([-2.0]),
    )
    # Peak stress s3 = 9/4 - p2/8, with cap r3=2. Two lifted LPs
    # represent the elastic t in [0,1] regime and the yielding endpoint
    # (tilde_p2=p2, tilde_p1+0.5*p2=-1, tilde_p1>=p1).
    A_t = np.array([[0.0, 0.0, 1.0], [0.0, 0.0, -1.0]])
    b_t = np.array([1.0, 0.0])
    elastic = MarginLP(
        "elastic-regime peak stress", source_A=np.column_stack((C, np.zeros(C.shape[0]))),
        objective=np.array([0.0, -0.125, 0.0]), constant=2.25, cap=2.0,
        A_ub=A_t, b_ub=b_t,
    )
    A_yield_ub = np.array([
        [0.0, 0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, -1.0, 0.0, 0.0],
        [1.0, 0.0, 0.0, -1.0, 0.0],  # p1 - tilde_p1 <= 0
    ])
    A_yield_eq = np.array([
        [0.0, 0.5, 0.0, 1.0, 0.0],   # tilde_p1 + 0.5*p2 = -1
        [0.0, -1.0, 0.0, 0.0, 1.0],  # tilde_p2 = p2
    ])
    yielding = MarginLP(
        "yielding-regime peak stress", source_A=np.column_stack((C, np.zeros((C.shape[0], 3)))),
        objective=np.array([0.0, -0.125, 0.0, 0.0, 0.0]),
        constant=2.25, cap=2.0, A_ub=A_yield_ub,
        b_ub=np.array([1.0, 0.0, 0.0]), A_eq=A_yield_eq,
        b_eq=np.array([-1.0, 0.0]),
    )
    # Exact peak region support values in the common normal template.
    vertices0 = np.array([[-3.0, 2.0], [-2.0, 2.0], [-3.0, 2.5]])
    peak_vertices = (up.M @ vertices0.T).T + up.b
    d1 = np.max(peak_vertices @ C.T, axis=0)
    initial_offsets = np.vstack((d0, d1))
    result = synthesize_phase_regions(
        C, [up, down], C.copy(), d0.copy(), initial_offsets,
        margins=[[elastic, yielding], []], width_weight=1e-6, tol=5e-7, max_iterations=25,
    )
    M, b = cycle_map([up, down])
    pstar = fixed_point(M, b)
    rho, rho_resid = find_contraction_rate(C, result.offsets[0], M, pstar)
    Lstress = centered_linear_radius(C, result.offsets[0], pstar, np.array([0.0, -0.125]))
    return {
        "C": C, "d0": d0, "d1": d1, "phases": [up, down],
        "result": result, "M": M, "b": b, "pstar": pstar,
        "rho": rho, "rho_resid": rho_resid, "Lstress": Lstress,
        "peak_vertices": peak_vertices,
    }


def make_yield_map(Q: Array, yielding: int, b_y: float, name: str) -> AffinePhase:
    """One-coordinate yielding map induced by an SPD stiffness matrix Q."""
    n = Q.shape[0]
    N = [j for j in range(n) if j != yielding]
    M = np.eye(n)
    M[yielding, :] = 0.0
    M[yielding, N] = -Q[yielding, N] / Q[yielding, yielding]
    b = np.zeros(n)
    b[yielding] = b_y
    return AffinePhase(name, M, b)


def random_network_trial(rng: np.random.Generator, trial: int) -> dict[str, float]:
    """Build a 2-DOF SPD-coupling cycle (yield coordinate 0, then 1).

    The signed slip-increment halfspaces are derived exactly from the maps.
    The phase-0 region is deliberately one-sided at the periodic orbit: both
    segment slip increments vanish at the fixed cycle, so a symmetric box
    would cross the sign-validity boundary. This tests map/LP synthesis,
    not load-event detection or full stress validity.
    """
    n = 2
    # Positive off-diagonal coupling gives a = Q_01/Q_00 in (0,1).
    off = float(rng.uniform(0.3, 0.65))
    Q = np.array([[2.0, off], [off, 2.0]])
    a = float(Q[0, 1] / Q[0, 0])
    b0 = float(rng.uniform(-1.0, 1.0))
    b1 = float(rng.uniform(-1.0, 1.0))
    ph0 = make_yield_map(Q, 0, b0, "yield-0")
    ph1 = make_yield_map(Q, 1, b1, "yield-1")
    Mcyc, bcyc = cycle_map([ph0, ph1])
    p0star = fixed_point(Mcyc, bcyc)
    p1star = ph0.M @ p0star + ph0.b

    # At phase 0, delta p_0 = -(z_1 + a z_2); choose sigma_0=+1,
    # hence z_1 + a z_2 <= 0. At phase 1, delta p_1=-(1-a^2)z_2;
    # choose sigma_1=-1, hence z_2 >= 0. Here z=p-p*_q.
    H0 = np.array([1.0, a])
    h0 = float(H0 @ p0star)
    H1 = np.array([0.0, -1.0])
    h1 = float(H1 @ p1star)

    # Pick a one-sided trapezoid around p*: z1 in [-r1,0],
    # z2 in [0,r2], z1+a*z2<=0. The width ratio r1/r2=1/a
    # makes the cycle map contract this polytope at rho=a^2.
    r2 = float(rng.uniform(0.01, 0.04))
    r1 = r2 / a
    initial_A = np.array([
        [1.0, 0.0], [-1.0, 0.0],
        [0.0, 1.0], [0.0, -1.0],
        H0,
    ])
    initial_d = np.array([
        p0star[0], -p0star[0] + r1,
        p0star[1] + r2, -p0star[1], h0,
    ])

    # The peak phase is the line image z1=-a*z2, z2 in [0,r2].
    peak_vertices = np.array([
        p1star,
        p1star + np.array([-a * r2, r2]),
    ])

    # Shared normal pool contains coordinate bounds and both orientations of
    # the signed-slip validity rows for both segments.
    rows = [np.eye(n)[0], -np.eye(n)[0], np.eye(n)[1], -np.eye(n)[1],
            H0, -H0, H1, -H1]
    C = np.asarray(rows)
    d0 = np.array([support(initial_A, initial_d, row)[0] for row in C])
    Apeak = np.array([
        [1.0, 0.0], [-1.0, 0.0],
        [0.0, 1.0], [0.0, -1.0],
        [1.0, a], [-1.0, -a],
        [0.0, -1.0], [0.0, 1.0],
    ])
    dpeak = np.array([np.max(peak_vertices @ row) for row in C])
    phases = [
        AffinePhase(ph0.name, ph0.M, ph0.b, H=H0.reshape(1, -1), h=np.array([h0])),
        AffinePhase(ph1.name, ph1.M, ph1.b, H=H1.reshape(1, -1), h=np.array([h1])),
    ]

    # A phase-0 affine stress functional with a known positive margin.
    stress_grad = rng.normal(size=n)
    stress_star = float(rng.uniform(-0.2, 0.2))
    stress_constant = stress_star - float(stress_grad @ p0star)
    variation = abs(float(stress_grad[0])) * r1 + abs(float(stress_grad[1])) * r2
    margin = MarginLP(
        f"random-stress-{trial}", C.copy(), stress_grad.copy(), stress_constant,
        stress_star + 1.15 * variation,
    )
    initial_offsets = np.vstack((d0, dpeak))

    result = synthesize_phase_regions(
        C, phases, initial_A, initial_d, initial_offsets,
        margins=[[margin], []], width_weight=1e-5, tol=1e-6, max_iterations=25,
    )
    rho, rho_resid = find_contraction_rate(C, result.offsets[0], Mcyc, p0star)
    if rho >= 1.0 + 1e-7:
        raise SynthesisError("returned noncontractive rate")

    # Compare the support-function decay certificate against random trajectories
    # drawn from the one-sided initial region. Rejection enforces H0.
    Lstress = centered_linear_radius(C, result.offsets[0], p0star, stress_grad)
    worst = 0.0
    accepted = 0
    for _ in range(500):
        z = np.array([-rng.random() * r1, rng.random() * r2])
        if z[0] + a * z[1] > 1e-12:
            continue
        p = p0star + z
        accepted += 1
        for k in range(8):
            stress = stress_star + float(stress_grad @ (p - p0star))
            bound = stress_star + Lstress * (rho ** k) + 3e-6
            worst = max(worst, stress - bound)
            p = Mcyc @ p + bcyc
    if accepted < 20:
        raise SynthesisError("could not sample enough points from initial sign-validity region")
    if worst > 3e-5:
        raise SynthesisError(f"margin-decay bound violated by {worst:.3g}")

    return {
        "rho": rho,
        "rho_exact": a * a,
        "rho_error": abs(rho - a * a),
        "gamma": result.gamma,
        "width": float(np.sum(result.phase_widths)),
        "worst_margin_bound_excess": worst,
        "dual_replay_residual": max(result.max_violation, rho_resid),
    }


def run_boundary() -> None:
    data = boundary_example()
    result: SynthesisResult = data["result"]  # type: ignore[assignment]
    M, b = data["M"], data["b"]
    pstar = data["pstar"]
    print("BOUNDARY EXAMPLE")
    print("cycle M =\n", M)
    print("cycle b =", b)
    print("fixed point =", pstar)
    print("synthesized offsets (trough, peak) =\n", result.offsets)
    print(f"LP iterations={result.iterations}, cuts={result.certificate_count}, "
          f"max violation={result.max_violation:.3g}")
    print(f"margin gamma={result.gamma:.9g}, phase widths={result.phase_widths.tolist()}")
    print(f"contraction rho={data['rho']:.10f}, replay residual={data['rho_resid']:.3g}")
    print(f"L_stress={data['Lstress']:.9g}; predicted peak gap <= L*rho^k")
    print("peak image vertices =\n", data["peak_vertices"])
    if np.linalg.norm(pstar - np.array([-2.0, 2.0]), ord=np.inf) > 1e-7:
        raise AssertionError("boundary fixed point regression failed")
    if abs(float(data["rho"]) - 0.25) > 2e-5:
        raise AssertionError("boundary contraction regression failed")
    if abs(result.gamma) > 2e-5:
        raise AssertionError("boundary margin regression failed: expected zero slack at fixed point")


def run_random_tests(count: int, seed: int) -> None:
    rng = np.random.default_rng(seed)
    records = []
    failures = []
    for i in range(count):
        try:
            records.append(random_network_trial(rng, i))
        except Exception as exc:  # Keep each randomized failure visible.
            failures.append((i, str(exc)))
    print("\nRANDOM SPD-COUPLING TESTS")
    print(f"seed={seed}, requested={count}, passed={len(records)}, failed={len(failures)}")
    if records:
        for key in ("rho", "rho_exact", "rho_error", "gamma", "width", "worst_margin_bound_excess", "dual_replay_residual"):
            values = np.array([r[key] for r in records], dtype=float)
            print(f"{key}: min={values.min():.6g}, median={np.median(values):.6g}, max={values.max():.6g}")
    for i, message in failures[:10]:
        print(f"FAIL trial {i}: {message}")
    if failures:
        raise SystemExit(1)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--random-tests", type=int, default=30)
    parser.add_argument("--seed", type=int, default=20261231)
    args = parser.parse_args()
    run_boundary()
    run_random_tests(args.random_tests, args.seed)


if __name__ == "__main__":
    main()
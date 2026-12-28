"""Certify one-sided branch-event derivatives with rational Krawczyk bounds.

The augmented event isolations prove a zero exists. This companion check
certifies the derivative of the active event function along each implicit
regime branch over the event Gamma box. It does not certify the full adjacent
continuation tubes.
"""
from __future__ import annotations

import json
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import sympy as sp

from certify_all import (
    Iv, Q, SYS, deriv_numeric, frac_to_obj, krawczyk, numeric_solve, obj_to_frac, poly_eval,
)
from certify_events import EVENTS, isolate

# A generous rational box for the branch derivative; Krawczyk must contract it.
DERIVATIVE_RADIUS = Fr(1, 100)
STATE_RADIUS = Fr(1, 10**7)
BRIDGE_WIDTH = Fr(1, 10**5)
EXPECTED_SIGN = {2: -1, 3: 1}


def certify(kind: int, event_record: dict) -> dict:
    vars_, Gam, eqs, jac, checks, dgam = SYS[kind]
    event_lo, event_hi = [obj_to_frac(v) for v in event_record["gamma_box"]]
    # Certify a one-sided bridge from the isolated event box into the adjacent
    # regular branch: Regime II approaches from the left; Regime III leaves
    # to the right. The event root lies inside [event_lo,event_hi].
    gamma_lo = event_lo - BRIDGE_WIDTH if kind == 2 else event_lo
    gamma_hi = event_hi if kind == 2 else event_hi + BRIDGE_WIDTH
    gamma_mid = (gamma_lo + gamma_hi) / 2
    event_center = [obj_to_frac(v) for v in event_record["center"][:-1]]
    center_float = numeric_solve(kind, [float(v) for v in event_center], float(gamma_mid))
    center = [Q(float(v)) for v in center_float]
    w0_float = deriv_numeric(kind, center_float, float(gamma_mid))
    w0 = [Q(float(v)) for v in w0_float]
    bridge_width = float(gamma_hi - gamma_lo)
    # As in the regular continuation certifier, use endpoint/midpoint
    # derivative samples only to propose boxes. Exact-rational Krawczyk
    # inclusion, not these samples, validates each accepted box.
    sample_derivatives = [
        deriv_numeric(
            kind,
            numeric_solve(kind, center_float.tolist(), float(g)),
            float(g),
        )
        for g in (gamma_lo, gamma_mid, gamma_hi)
    ]
    derivative_bounds = [
        max(abs(sample[i]) for sample in sample_derivatives)
        for i in range(len(vars_))
    ]
    inclusion = None
    for scale in (1.0, 1.2, 1.5, 2.0, 3.0, 4.0, 6.0):
        radii = [
            Q(round(max(derivative_bounds[i] * bridge_width * scale,
                        1.5 * bridge_width, 2e-7), 12))
            for i in range(len(vars_))
        ]
        trial = krawczyk(kind, center, radii, gamma_lo, gamma_hi)
        if trial[0]:
            inclusion = (radii, trial)
            break
    if inclusion is None:
        raise ArithmeticError(f"branch bridge inclusion failed for regime {kind}")
    radii, (ok, margin, chk, box, K, Yr, Jiv) = inclusion
    # H(w) = J(X,Gamma) w + F_Gamma(X,Gamma) = 0.
    state_map = {v: box[i] for i, v in enumerate(vars_)}
    state_map[Gam] = Iv(gamma_lo, gamma_hi)
    dgam_iv = [poly_eval(expr, state_map) for expr in dgam]
    H0 = []
    for i in range(len(vars_)):
        value = dgam_iv[i]
        for j in range(len(vars_)):
            value = value + Jiv[i][j] * Iv(w0[j])
        H0.append(value)

    derivative_variation = [
        max(abs(float(sample[i]) - float(w0[i])) for sample in sample_derivatives)
        for i in range(len(vars_))
    ]
    derivative_base_radii = [
        max(DERIVATIVE_RADIUS, Q(2.0 * derivative_variation[i] + 1e-5))
        for i in range(len(vars_))
    ]
    derivative_inclusion = None
    for scale in (1.0, 1.5, 2.0, 3.0, 5.0):
        wr = [Q(float(v) * scale) for v in derivative_base_radii]
        wbox = [Iv(w0[i] - wr[i], w0[i] + wr[i]) for i in range(len(vars_))]
        W = []
        for i in range(len(vars_)):
            value = Iv(w0[i])
            for j in range(len(vars_)):
                value = value - Iv(Yr[i][j]) * H0[j]
            for j in range(len(vars_)):
                mij = Iv(1 if i == j else 0)
                for ell in range(len(vars_)):
                    mij = mij - Iv(Yr[i][ell]) * Jiv[ell][j]
                value = value + mij * Iv(-wr[j], wr[j])
            W.append(value)
        if all(W[i].lo > wbox[i].lo and W[i].hi < wbox[i].hi
               for i in range(len(vars_))):
            derivative_inclusion = (wr, wbox, W)
            break

    if derivative_inclusion is None:
        raise ArithmeticError(f"differentiated-system Krawczyk inclusion failed for regime {kind}")
    wr, wbox, W = derivative_inclusion

    w_inter = [W[i].intersect(wbox[i]) for i in range(len(vars_))]
    if any(v is None for v in w_inter):
        raise ArithmeticError("empty derivative intersection")

    event_name = EVENTS[kind]
    event_expr = checks[event_name]
    grad = [poly_eval(sp.diff(event_expr, v), state_map) for v in vars_]
    derivative = Iv(0)
    for i in range(len(vars_)):
        derivative = derivative + grad[i] * w_inter[i]

    sign = EXPECTED_SIGN[kind]
    if sign < 0 and derivative.hi >= 0:
        raise ArithmeticError(f"event derivative is not strictly negative: {derivative}")
    if sign > 0 and derivative.lo <= 0:
        raise ArithmeticError(f"event derivative is not strictly positive: {derivative}")

    return {
        "regime": kind,
        "event": event_name,
        "gamma_box": [frac_to_obj(gamma_lo), frac_to_obj(gamma_hi)],
        "bridge_side": "left" if kind == 2 else "right",
        "bridge_width": frac_to_obj(BRIDGE_WIDTH),
        "branch_tube_strict_inclusion": True,
        "differentiated_system_strict_inclusion": True,
        "event_derivative": [frac_to_obj(derivative.lo), frac_to_obj(derivative.hi)],
        "expected_sign": sign,
        "state_tube_margin": frac_to_obj(margin),
    }


def main() -> None:
    records = {k: isolate(k) for k in (2, 3)}
    output = [certify(k, records[k]) for k in (2, 3)]
    path = Path("artifacts/event_derivative_certificates.json")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"certificates": output}, indent=2) + chr(10), encoding="utf-8")
    print(json.dumps({"output": str(path), "certificates": output}, indent=2))


if __name__ == "__main__":
    main()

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
    Iv, Q, SYS, deriv_numeric, frac_to_obj, krawczyk, obj_to_frac, poly_eval,
)
from certify_events import EVENTS, isolate

# A generous rational box for the branch derivative; Krawczyk must contract it.
DERIVATIVE_RADIUS = Fr(1, 10**4)
STATE_RADIUS = Fr(1, 10**7)
EXPECTED_SIGN = {2: -1, 3: 1}


def certify(kind: int, event_record: dict) -> dict:
    vars_, Gam, eqs, jac, checks, dgam = SYS[kind]
    gamma_lo, gamma_hi = [obj_to_frac(v) for v in event_record["gamma_box"]]
    center = [obj_to_frac(v) for v in event_record["center"][:-1]]
    radii = [STATE_RADIUS] * len(vars_)

    ok, margin, chk, box, K, Yr, Jiv = krawczyk(
        kind, center, radii, gamma_lo, gamma_hi
    )
    if not ok:
        raise ArithmeticError(f"branch tube inclusion failed at regime {kind} event")

    gamma_mid = (gamma_lo + gamma_hi) / 2
    w0_float = deriv_numeric(kind, np.asarray([float(v) for v in center]), float(gamma_mid))
    w0 = [Q(float(v)) for v in w0_float]
    wr = [DERIVATIVE_RADIUS] * len(vars_)
    wbox = [Iv(w0[i] - wr[i], w0[i] + wr[i]) for i in range(len(vars_))]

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

    if not all(W[i].lo > wbox[i].lo and W[i].hi < wbox[i].hi for i in range(len(vars_))):
        raise ArithmeticError(f"differentiated-system Krawczyk inclusion failed for regime {kind}")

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

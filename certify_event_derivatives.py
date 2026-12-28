"""Certify one-sided branch-event derivatives with rational Krawczyk bounds.

The augmented event isolations prove a zero exists. This companion check
certifies the derivative of the active event function along each implicit
regime branch. It adaptively subdivides the one-sided bridge; every accepted
slab has strict state and differentiated-system Krawczyk inclusions.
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

DERIVATIVE_RADIUS = Fr(1, 100)
BRIDGE_WIDTH = Fr(1, 100000)
EXPECTED_SIGN = {2: -1, 3: 1}
MAX_SUBDIVISION_DEPTH = 12


def _certify_slab(kind: int, gamma_lo: Fr, gamma_hi: Fr,
                  seed: list[float], depth: int = 0) -> tuple[list[dict], np.ndarray]:
    """Certify one slab, bisecting exactly if either inclusion is too wide."""
    vars_, Gam, eqs, jac, checks, dgam = SYS[kind]
    gamma_mid = (gamma_lo + gamma_hi) / 2
    center_float = numeric_solve(kind, seed, float(gamma_mid))
    w0_float = deriv_numeric(kind, center_float, float(gamma_mid))
    sample_derivatives = [
        deriv_numeric(kind, numeric_solve(kind, center_float.tolist(), float(g)),
                      float(g))
        for g in (gamma_lo, gamma_mid, gamma_hi)
    ]
    width = float(gamma_hi - gamma_lo)
    derivative_bounds = [
        max(abs(sample[i]) for sample in sample_derivatives)
        for i in range(len(vars_))
    ]

    state_inclusion = None
    for scale in (1.0, 1.2, 1.5, 2.0, 3.0, 4.0, 6.0, 10.0):
        radii = [
            Q(round(max(derivative_bounds[i] * width * scale,
                        1.5 * width, 2e-7), 12))
            for i in range(len(vars_))
        ]
        trial = krawczyk(kind, [Q(float(v)) for v in center_float], radii,
                         gamma_lo, gamma_hi)
        if trial[0]:
            state_inclusion = (radii, trial)
            break

    if state_inclusion is not None:
        radii, (ok, margin, chk, box, K, Yr, Jiv) = state_inclusion
        state_map = {v: box[i] for i, v in enumerate(vars_)}
        state_map[Gam] = Iv(gamma_lo, gamma_hi)
        dgam_iv = [poly_eval(expr, state_map) for expr in dgam]
        H0 = []
        for i in range(len(vars_)):
            value = dgam_iv[i]
            for j in range(len(vars_)):
                value = value + Jiv[i][j] * Iv(w0_float[j])
            H0.append(value)

        derivative_variation = [
            max(abs(float(sample[i]) - float(w0_float[i]))
                for sample in sample_derivatives)
            for i in range(len(vars_))
        ]
        derivative_base_radii = [
            max(DERIVATIVE_RADIUS, Q(2.0 * derivative_variation[i] + 1e-5))
            for i in range(len(vars_))
        ]
        derivative_inclusion = None
        for scale in (1.0, 1.5, 2.0, 3.0, 5.0, 8.0, 12.0):
            wr = [Q(float(v) * scale) for v in derivative_base_radii]
            wbox = [Iv(Q(float(w0_float[i])) - wr[i],
                       Q(float(w0_float[i])) + wr[i])
                    for i in range(len(vars_))]
            W = []
            for i in range(len(vars_)):
                value = Iv(Q(float(w0_float[i])))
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

        if derivative_inclusion is not None:
            wr, wbox, W = derivative_inclusion
            w_inter = [W[i].intersect(wbox[i]) for i in range(len(vars_))]
            if all(v is not None for v in w_inter):
                event_expr = checks[EVENTS[kind]]
                grad = [poly_eval(sp.diff(event_expr, v), state_map)
                        for v in vars_]
                derivative = Iv(0)
                for i in range(len(vars_)):
                    derivative = derivative + grad[i] * w_inter[i]
                sign = EXPECTED_SIGN[kind]
                sign_ok = (derivative.hi < 0 if sign < 0
                           else derivative.lo > 0)
                if sign_ok:
                    record = {
                        "gamma_box": [frac_to_obj(gamma_lo),
                                      frac_to_obj(gamma_hi)],
                        "subdivision_depth": depth,
                        "state_tube_strict_inclusion": True,
                        "differentiated_system_strict_inclusion": True,
                        "event_derivative": [frac_to_obj(derivative.lo),
                                             frac_to_obj(derivative.hi)],
                        "expected_sign": sign,
                        "state_tube_margin": frac_to_obj(margin),
                    }
                    return [record], center_float

    if depth >= MAX_SUBDIVISION_DEPTH:
        raise ArithmeticError(
            f"could not certify regime {kind} slab "
            f"[{gamma_lo}, {gamma_hi}] by depth {depth}"
        )

    mid = (gamma_lo + gamma_hi) / 2
    left, left_center = _certify_slab(
        kind, gamma_lo, mid, center_float.tolist(), depth + 1)
    right, right_center = _certify_slab(
        kind, mid, gamma_hi, left_center.tolist(), depth + 1)
    return left + right, right_center


def certify(kind: int, event_record: dict) -> dict:
    event_lo, event_hi = [obj_to_frac(v) for v in event_record["gamma_box"]]
    # Regime II approaches the event from the left; regime III leaves to the
    # right. Keep the isolated event enclosure itself inside the certified
    # bridge rather than replacing it with a floating-point event estimate.
    gamma_lo = event_lo - BRIDGE_WIDTH if kind == 2 else event_lo
    gamma_hi = event_hi if kind == 2 else event_hi + BRIDGE_WIDTH
    event_center = [float(obj_to_frac(v)) for v in event_record["center"][:-1]]
    slabs, _ = _certify_slab(kind, gamma_lo, gamma_hi, event_center)
    if not slabs:
        raise ArithmeticError(f"empty derivative certificate for regime {kind}")
    return {
        "regime": kind,
        "event": EVENTS[kind],
        "gamma_box": [frac_to_obj(gamma_lo), frac_to_obj(gamma_hi)],
        "bridge_side": "left" if kind == 2 else "right",
        "bridge_width": frac_to_obj(BRIDGE_WIDTH),
        "adaptive_slab_count": len(slabs),
        "all_slabs_strictly_certified": True,
        "slabs": slabs,
    }


def main() -> None:
    records = {k: isolate(k) for k in (2, 3)}
    output = [certify(k, records[k]) for k in (2, 3)]
    path = Path("artifacts/event_derivative_certificates.json")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"certificates": output}, indent=2) + chr(10),
                    encoding="utf-8")
    print(json.dumps({"output": str(path), "certificates": output}, indent=2))


if __name__ == "__main__":
    main()

"""Isolate regime-transition events with exact-rational Krawczyk boxes.

This supplements certify_all.py. Regime I's a_p=0 event is distinct from the
coincident A=0 and tau-phi0=0 events in regimes II and III. These isolated
events do not by themselves certify adjacent regime tubes or sign conditions.
"""
from __future__ import annotations

import json
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import sympy as sp

from certify_all import Iv, Q, SYS, frac_to_obj, obj_to_frac, poly_eval, verify_preconditioner_nonsingular

# Approximate event seeds, ordered as (state variables..., Gamma). Newton is
# used only to locate a center; the interval Krawczyk inclusion is the proof.
SEEDS = {
    1: [0.297887002375, 0.627701743224, 0.761013944561,
        0.872935913408, 0.0, 0.383722464119, 0.114599011769,
        0.084232466926, 0.344358754031, 0.186984190674],
    2: [0.0, 0.734659315598, 0.432854410193, 0.645292794233,
        0.032290643503, 0.343326414964, 0.142155787541,
        0.463801920994, 0.388121647382],
    3: [0.734659315598, 0.432854410193, 0.645292794233,
        0.032290643503, 0.343326414964, 0.142155787541,
        0.463801920994, 0.388121647382],
}
EVENTS = {1: "ap", 2: "A", 3: "tau-phi0"}
RADIUS_STATE = Fr(1, 10**7)
RADIUS_GAMMA = Fr(1, 10**10)


def isolate(kind: int) -> dict:
    vars_, Gam, eqs, _, checks, _ = SYS[kind]
    event = checks[EVENTS[kind]]
    keys = vars_ + [Gam]
    equations = eqs + [event]
    n = len(keys)
    f_expr = sp.lambdify(keys, equations, "numpy")
    j_expr = sp.lambdify(keys, [[sp.diff(e, v) for v in keys] for e in equations], "numpy")

    x = np.array(SEEDS[kind], dtype=float)
    for _ in range(20):
        residual = np.asarray(f_expr(*x), dtype=float).reshape(-1)
        jac = np.asarray(j_expr(*x), dtype=float)
        step = np.linalg.solve(jac, -residual)
        x += step
        if np.max(np.abs(step)) < 1e-14:
            break
    if np.max(np.abs(np.asarray(f_expr(*x), dtype=float))) > 1e-10:
        raise ArithmeticError(f"event Newton center failed for regime {kind}")

    # Decimal rounding gives a stable, explicit center. All subsequent
    # interval arithmetic and the preconditioner determinant check are exact.
    center = [Fr(str(round(float(v), 12))) for v in x]
    radii = [RADIUS_STATE] * len(vars_) + [RADIUS_GAMMA]
    box = [Iv(center[i] - radii[i], center[i] + radii[i]) for i in range(n)]

    vm_center = {v: Iv(center[i]) for i, v in enumerate(keys)}
    vm_box = {v: box[i] for i, v in enumerate(keys)}
    Fc = [poly_eval(e, vm_center) for e in equations]
    Jiv = [[poly_eval(sp.diff(e, v), vm_box) for v in keys] for e in equations]

    J0 = np.asarray(j_expr(*[float(v) for v in center]), dtype=float)
    Y = np.linalg.inv(J0)
    Yr = [[Q(Y[i, j]) for j in range(n)] for i in range(n)]
    det = verify_preconditioner_nonsingular(Yr)

    K = []
    for i in range(n):
        value = Iv(center[i])
        for j in range(n):
            value = value - Iv(Yr[i][j]) * Fc[j]
        for j in range(n):
            mij = Iv(1 if i == j else 0)
            for ell in range(n):
                mij = mij - Iv(Yr[i][ell]) * Jiv[ell][j]
            value = value + mij * Iv(-radii[j], radii[j])
        K.append(value)

    included = all(K[i].lo > box[i].lo and K[i].hi < box[i].hi for i in range(n))
    if not included:
        raise ArithmeticError(f"Krawczyk event inclusion failed for regime {kind}")

    return {
        "regime": kind,
        "event": EVENTS[kind],
        "gamma_box": [frac_to_obj(box[-1].lo), frac_to_obj(box[-1].hi)],
        "krawczyk_gamma": [frac_to_obj(K[-1].lo), frac_to_obj(K[-1].hi)],
        "center": [frac_to_obj(v) for v in center],
        "radii": [frac_to_obj(v) for v in radii],
        "preconditioner_determinant": str(det),
        "strict_inclusion": True,
        "note": "Event root isolated; adjacent branch sign/tube coverage is not certified by this record.",
    }


def main() -> None:
    records = [isolate(k) for k in (1, 2, 3)]
    # Regime I's a_p=0 event is a separate transition. Only the regime II
    # A=0 and regime III tau-phi0=0 boxes are expected to enclose the same
    # transition, so compare those two exact rational intervals only.
    paired = [r for r in records if r["regime"] in (2, 3)]
    if len(paired) != 2:
        raise ArithmeticError("expected exactly the regime II/III event pair")
    lo = max(obj_to_frac(r["gamma_box"][0]) for r in paired)
    hi = min(obj_to_frac(r["gamma_box"][1]) for r in paired)
    if lo > hi:
        raise ArithmeticError("regime II/III transition event enclosures do not overlap: " + repr([(r["regime"], r["gamma_box"]) for r in paired]))
    out = Path("artifacts/regime_events.json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({"events": records,
        "common_gamma_overlap_regimes_2_3": [frac_to_obj(lo), frac_to_obj(hi)],
        "separate_regime_1_event": records[0]["gamma_box"]},
        indent=2) + chr(10), encoding="utf-8")
    print(f"Certified three event boxes; regime II/III Gamma overlap [{lo}, {hi}]; regime I is separate")


if __name__ == "__main__":
    main()

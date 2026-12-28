"""Certify the four endpoint sign events omitted from the Regime I-III tubes.

The event roots, one-sided bridges, and the remainder of each formerly
exempted endpoint slab are certified with exact-rational interval Krawczyk
arithmetic. Newton is used only to locate centers.
"""
from __future__ import annotations

import json
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import sympy as sp

from certify_all import (
    Iv, Q, SYS, deriv_numeric, frac_to_obj, krawczyk, numeric_solve,
    obj_to_frac, poly_eval, segment, verify_preconditioner_nonsingular,
)

EVENT_SPECS = (
    (1, "1-mu", +1, "right",
     [0.238254410277, 0.688829199974, 0.811170800026, 1.0,
      0.872727694558, 0.872727694558, 0.0, 0.0, 0.0, 0.164116594822]),
    (1, "ap", -1, "left",
     [0.297887002375, 0.627701743224, 0.761013944561, 0.872935913408,
      0.0, 0.383722464119, 0.114599011769, 0.084232466926,
      0.344358754031, 0.186984190674]),
    (2, "Gam-AB", +1, "right",
     [0.297887002375, 0.627701743224, 0.761013944561, 0.872935913408,
      0.383722464119, 0.114599011769, 0.084232466926,
      0.344358754031, 0.186984190674]),
    (3, "am", -1, "left",
     [0.728046801208, 0.431592689922, 0.630115396164, 0.0,
      0.358472168348, 0.148227055643, 0.470475905033, 0.389326211392]),
)
STATE_RADIUS = Fr(1, 10**7)
GAMMA_RADIUS = Fr(1, 10**10)
BRIDGE_WIDTH = Fr(1, 10**5)
MAX_DEPTH = 12

# The boundaries are the exact decimal endpoints of the four skipped slabs
# in the original krawczyk_all.json artifact.
REMAINDER_SPECS = (
    (1, "1-mu", "lower", Fr("0.165116594821")),
    (1, "ap", "upper", Fr("0.18686633258266105")),
    (2, "Gam-AB", "lower", Fr("0.1889")),
    (3, "am", "upper", Fr("0.38931289748199976")),
)


def _event_system(kind: int, event: str):
    vars_, gam, eqs, _, checks, _ = SYS[kind]
    if event not in checks:
        raise KeyError(f"unknown event {event!r} for regime {kind}")
    keys = vars_ + [gam]
    equations = eqs + [checks[event]]
    return vars_, gam, keys, equations


def isolate_event(kind: int, event: str, seed: list[float]) -> dict:
    vars_, gam, keys, equations = _event_system(kind, event)
    n = len(keys)
    f = sp.lambdify(keys, equations, "numpy")
    jac_expr = sp.Matrix(equations).jacobian(keys)
    jf = sp.lambdify(keys, jac_expr, "numpy")

    x = np.asarray(seed, dtype=float)
    for _ in range(30):
        residual = np.asarray(f(*x), dtype=float).reshape(-1)
        jac = np.asarray(jf(*x), dtype=float)
        step = np.linalg.solve(jac, -residual)
        x += step
        if np.max(np.abs(step)) < 1e-14:
            break
    if np.max(np.abs(np.asarray(f(*x), dtype=float))) > 1e-10:
        raise ArithmeticError(f"event Newton center failed: regime={kind}, event={event}")

    center = [Q(str(round(float(v), 12))) for v in x]
    radii = [STATE_RADIUS] * len(vars_) + [GAMMA_RADIUS]
    box = [Iv(center[i] - radii[i], center[i] + radii[i]) for i in range(n)]

    vm_center = {v: Iv(center[i]) for i, v in enumerate(keys)}
    vm_box = {v: box[i] for i, v in enumerate(keys)}
    fc = [poly_eval(e, vm_center) for e in equations]
    jiv = [[poly_eval(sp.diff(e, v), vm_box) for v in keys]
           for e in equations]

    j0 = np.asarray(jf(*[float(v) for v in center]), dtype=float)
    y = np.linalg.inv(j0)
    yr = [[Q(y[i, j]) for j in range(n)] for i in range(n)]
    det = verify_preconditioner_nonsingular(yr)

    image = []
    for i in range(n):
        value = Iv(center[i])
        for j in range(n):
            value = value - Iv(yr[i][j]) * fc[j]
        for j in range(n):
            mij = Iv(1 if i == j else 0)
            for ell in range(n):
                mij = mij - Iv(yr[i][ell]) * jiv[ell][j]
            value = value + mij * Iv(-radii[j], radii[j])
        image.append(value)

    included = all(image[i].lo > box[i].lo and image[i].hi < box[i].hi
                   for i in range(n))
    if not included:
        raise ArithmeticError(f"event Krawczyk inclusion failed: {kind}/{event}")
    margin = min(min(image[i].lo - box[i].lo, box[i].hi - image[i].hi)
                 for i in range(n))
    return {
        "regime": kind,
        "event": event,
        "gamma_box": [frac_to_obj(box[-1].lo), frac_to_obj(box[-1].hi)],
        "krawczyk_gamma": [frac_to_obj(image[-1].lo), frac_to_obj(image[-1].hi)],
        "center": [frac_to_obj(v) for v in center],
        "krawczyk_image": [[frac_to_obj(v.lo), frac_to_obj(v.hi)]
                           for v in image],
        "radii": [frac_to_obj(v) for v in radii],
        "preconditioner_determinant": str(det),
        "minimum_inclusion_margin": frac_to_obj(margin),
        "minimum_inclusion_margin_float": float(margin),
        "strict_inclusion": True,
    }


def _certify_bridge_slab(kind: int, event: str, expected_sign: int,
                         lo: Fr, hi: Fr, seed: list[float],
                         depth: int = 0):
    vars_, gam, eqs, _, checks, dgam = SYS[kind]
    mid = (lo + hi) / 2
    z = numeric_solve(kind, seed, float(mid))
    w0 = deriv_numeric(kind, z, float(mid))
    samples = [
        deriv_numeric(kind, numeric_solve(kind, z.tolist(), float(g)), float(g))
        for g in (lo, mid, hi)
    ]
    width = float(hi - lo)
    derivative_bounds = [
        max(abs(float(sample[i])) for sample in samples)
        for i in range(len(vars_))
    ]

    state_trial = None
    for scale in (1.0, 1.2, 1.5, 2.0, 3.0, 4.0, 6.0, 10.0):
        radii = [
            Q(round(max(derivative_bounds[i] * width * scale,
                        1.5 * width, 2e-7), 12))
            for i in range(len(vars_))
        ]
        trial = krawczyk(kind, [Q(float(v)) for v in z], radii, lo, hi)
        if trial[0]:
            state_trial = (radii, trial)
            break

    if state_trial is not None:
        radii, (ok, margin, checks_lower, box, image, yr, jiv) = state_trial
        # The event check itself is proved positive on this one-sided
        # bridge by the event-box root plus the strict derivative sign below.
        # Require every other branch check directly from the state tube.
        bad = {name: value for name, value in checks_lower.items()
               if value < 0 and name != event}
        if not bad:
            state_map = {v: box[i] for i, v in enumerate(vars_)}
            state_map[gam] = Iv(lo, hi)
            dgam_iv = [poly_eval(expr, state_map) for expr in dgam]
            h0 = []
            for i in range(len(vars_)):
                value = dgam_iv[i]
                for j in range(len(vars_)):
                    value = value + jiv[i][j] * Iv(Q(float(w0[j])))
                h0.append(value)

            variation = [
                max(abs(float(sample[i]) - float(w0[i])) for sample in samples)
                for i in range(len(vars_))
            ]
            base = [
                max(Q(0.01), Q(2.0 * variation[i] + 1e-5))
                for i in range(len(vars_))
            ]
            for scale in (1.0, 1.5, 2.0, 3.0, 5.0, 8.0, 12.0):
                wr = [Q(float(v) * scale) for v in base]
                wbox = [Iv(Q(float(w0[i])) - wr[i],
                           Q(float(w0[i])) + wr[i])
                        for i in range(len(vars_))]
                wimage = []
                for i in range(len(vars_)):
                    value = Iv(Q(float(w0[i])))
                    for j in range(len(vars_)):
                        value = value - Iv(yr[i][j]) * h0[j]
                    for j in range(len(vars_)):
                        mij = Iv(1 if i == j else 0)
                        for ell in range(len(vars_)):
                            mij = mij - Iv(yr[i][ell]) * jiv[ell][j]
                        value = value + mij * Iv(-wr[j], wr[j])
                    wimage.append(value)
                wincluded = all(wimage[i].lo > wbox[i].lo and
                                wimage[i].hi < wbox[i].hi
                                for i in range(len(vars_)))
                if not wincluded:
                    continue
                winter = [wimage[i].intersect(wbox[i])
                          for i in range(len(vars_))]
                event_expr = checks[event]
                grad = [poly_eval(sp.diff(event_expr, v), state_map)
                        for v in vars_]
                derivative = poly_eval(sp.diff(event_expr, gam), state_map)
                for i in range(len(vars_)):
                    derivative = derivative + grad[i] * winter[i]
                sign_ok = (derivative.lo > 0 if expected_sign > 0
                           else derivative.hi < 0)
                if sign_ok:
                    record = {
                        "gamma_box": [frac_to_obj(lo), frac_to_obj(hi)],
                        "state_tube_strict_inclusion": True,
                        "differentiated_system_strict_inclusion": True,
                        "state_tube_margin": frac_to_obj(margin),
                        "event_derivative": [frac_to_obj(derivative.lo),
                                             frac_to_obj(derivative.hi)],
                        "expected_sign": expected_sign,
                        "minimum_branch_check_lower_bounds": {
                            name: frac_to_obj(value)
                            for name, value in checks_lower.items()
                        },
                        "subdivision_depth": depth,
                    }
                    return [record], z

    if depth >= MAX_DEPTH:
        raise ArithmeticError(
            f"could not certify {kind}/{event} bridge [{lo}, {hi}]"
        )
    middle = (lo + hi) / 2
    left, left_center = _certify_bridge_slab(
        kind, event, expected_sign, lo, middle, z.tolist(), depth + 1)
    right, right_center = _certify_bridge_slab(
        kind, event, expected_sign, middle, hi, left_center.tolist(), depth + 1)
    return left + right, right_center


def certify_bridge(spec: tuple, event_record: dict) -> dict:
    kind, event, expected_sign, side, _ = spec
    event_lo, event_hi = [obj_to_frac(v) for v in event_record["gamma_box"]]
    # Include the complete isolated event box in the derivative tube.
    # This proves the event-function orientation from the root itself to the
    # outer bridge endpoint; certifying only the exterior bridge would leave
    # the short root-to-box-boundary segment unjustified.
    if side == "right":
        lo, hi = event_lo, event_hi + BRIDGE_WIDTH
    else:
        lo, hi = event_lo - BRIDGE_WIDTH, event_hi
    seed = [float(obj_to_frac(v)) for v in event_record["center"][:-1]]
    slabs, _ = _certify_bridge_slab(kind, event, expected_sign, lo, hi, seed)
    return {
        "regime": kind,
        "event": event,
        "side": side,
        "gamma_box": [frac_to_obj(lo), frac_to_obj(hi)],
        "bridge_width": frac_to_obj(BRIDGE_WIDTH),
        "slab_count": len(slabs),
        "all_slabs_strictly_certified": True,
        "slabs": slabs,
    }


def _certify_remainder_slab(kind: int, lo: float, hi: float,
                            seed: list[float], depth: int = 0):
    record, z, _ = segment(kind, lo, hi, seed, skip_checks=())
    if record is not None:
        record["skipped"] = []
        return [record], z
    if depth >= MAX_DEPTH:
        raise ArithmeticError(f"remainder tube failed: regime={kind}, [{lo}, {hi}]")
    mid = (lo + hi) / 2.0
    left, left_center = _certify_remainder_slab(
        kind, lo, mid, seed, depth + 1)
    right, right_center = _certify_remainder_slab(
        kind, mid, hi, [float(v) for v in left_center], depth + 1)
    return left + right, right_center


def certify_remainder(spec: tuple, event_record: dict) -> dict:
    kind, event, side, fixed_endpoint = spec
    event_lo, event_hi = [obj_to_frac(v) for v in event_record["gamma_box"]]
    if side == "lower":
        lo = float(event_hi + BRIDGE_WIDTH)
        hi = float(fixed_endpoint)
    else:
        lo = float(fixed_endpoint)
        hi = float(event_lo - BRIDGE_WIDTH)
    seed = [float(obj_to_frac(v)) for v in event_record["center"][:-1]]
    slabs, _ = _certify_remainder_slab(kind, lo, hi, seed)
    return {
        "regime": kind,
        "event": event,
        "gamma_box": [Q(lo).__str__(), Q(hi).__str__()],
        "slab_count": len(slabs),
        "all_checks_strictly_positive": True,
        "skipped_checks": [],
        "slabs": slabs,
    }


def verify_shared_transition(i_event: dict, ii_event: dict) -> dict:
    # Regime I variables: A,B,N,mu,ap,am,lam,tau,xi,Gamma.
    # Regime II variables: A,B,N,mu,am,lam,tau,xi,Gamma.
    pairs = ((0, 0), (1, 1), (2, 2), (3, 3),
             (5, 4), (6, 5), (7, 6), (8, 7), (9, 8))
    overlap = []
    for i, j in pairs:
        a = [obj_to_frac(v) for v in i_event["krawczyk_image"][i]]
        b = [obj_to_frac(v) for v in ii_event["krawczyk_image"][j]]
        lo, hi = max(a[0], b[0]), min(a[1], b[1])
        if lo >= hi:
            raise ArithmeticError(
                f"I/II transition images do not overlap for shared coordinate {i}/{j}"
            )
        overlap.append({"regime_I_coordinate": i, "regime_II_coordinate": j,
                        "overlap": [frac_to_obj(lo), frac_to_obj(hi)]})
    return {"strict_shared_state_and_gamma_overlap": True, "coordinates": overlap}


def main() -> None:
    events = {}
    for spec in EVENT_SPECS:
        kind, event, _, _, seed = spec
        events[(kind, event)] = isolate_event(kind, event, seed)

    transition_match = verify_shared_transition(
        events[(1, "ap")], events[(2, "Gam-AB")])

    bridges = [
        certify_bridge(spec, events[(spec[0], spec[1])])
        for spec in EVENT_SPECS
    ]
    remainders = [
        certify_remainder(spec, events[(spec[0], spec[1])])
        for spec in REMAINDER_SPECS
    ]

    output = {
        "status": "EXACT_RATIONAL_ENDPOINT_PARTITION_CERTIFIED",
        "event_certificates": list(events.values()),
        "regime_I_II_transition_match": transition_match,
        "bridge_certificates": bridges,
        "remainder_certificates": remainders,
        "skipped_checks": [],
        "all_event_boxes_strict": True,
        "all_bridges_strict": True,
        "all_remainder_checks_strictly_positive": True,
    }
    path = Path("artifacts/endpoint_sign_certificates.json")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(output, indent=2) + chr(10), encoding="utf-8")
    print(json.dumps({
        "output": str(path),
        "events": len(events),
        "bridges": sum(x["slab_count"] for x in bridges),
        "remainder_slabs": sum(x["slab_count"] for x in remainders),
        "shared_transition_coordinates": len(transition_match["coordinates"]),
        "skipped_checks": output["skipped_checks"],
    }, indent=2))


if __name__ == "__main__":
    main()

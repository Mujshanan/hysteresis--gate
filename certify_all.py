from __future__ import annotations

import argparse
import hashlib
import json
import math
import time
from dataclasses import dataclass
from fractions import Fraction as Fr
from pathlib import Path
from typing import Any

import numpy as np
import sympy as sp


def Q(x: Any) -> Fr:
    if isinstance(x, Fr):
        return x
    if isinstance(x, sp.Rational):
        return Fr(int(x.p), int(x.q))
    if isinstance(x, sp.Integer):
        return Fr(int(x))
    if isinstance(x, int):
        return Fr(x)
    if isinstance(x, float):
        if not math.isfinite(x):
            raise ValueError("Non-finite interval endpoint")
        return Fr.from_float(x)
    return Fr(x)


def frac_to_obj(q: Fr) -> dict[str, str]:
    return {"numerator": str(q.numerator), "denominator": str(q.denominator)}


def obj_to_frac(obj: Any) -> Fr:
    if isinstance(obj, dict) and "numerator" in obj and "denominator" in obj:
        return Fr(int(obj["numerator"]), int(obj["denominator"]))
    return Q(obj)


@dataclass(frozen=True)
class Iv:
    """Exact-rational closed interval [lo, hi]."""

    lo: Fr
    hi: Fr

    def __init__(self, lo: Any, hi: Any = None) -> None:
        q_lo = Q(lo)
        q_hi = q_lo if hi is None else Q(hi)
        if q_lo > q_hi:
            raise ValueError(f"Invalid interval: {q_lo} > {q_hi}")
        object.__setattr__(self, "lo", q_lo)
        object.__setattr__(self, "hi", q_hi)

    def __add__(self, other: Any) -> Iv:
        o = other if isinstance(other, Iv) else Iv(other)
        return Iv(self.lo + o.lo, self.hi + o.hi)

    __radd__ = __add__

    def __neg__(self) -> Iv:
        return Iv(-self.hi, -self.lo)

    def __sub__(self, other: Any) -> Iv:
        o = other if isinstance(other, Iv) else Iv(other)
        return self + (-o)

    def __rsub__(self, other: Any) -> Iv:
        return Iv(other) - self

    def __mul__(self, other: Any) -> Iv:
        o = other if isinstance(other, Iv) else Iv(other)
        prods = (
            self.lo * o.lo,
            self.lo * o.hi,
            self.hi * o.lo,
            self.hi * o.hi,
        )
        return Iv(min(prods), max(prods))

    __rmul__ = __mul__

    def __pow__(self, n: int) -> Iv:
        if not isinstance(n, int) or n < 0:
            raise ValueError("Only nonnegative integer powers are supported")
        if n == 0:
            return Iv(Fr(1))
        if n % 2 == 1:
            return Iv(self.lo**n, self.hi**n)
        upper = max(self.lo**n, self.hi**n)
        lower = Fr(0) if self.lo <= 0 <= self.hi else min(self.lo**n, self.hi**n)
        return Iv(lower, upper)

    def __truediv__(self, other: Any) -> Iv:
        o = other if isinstance(other, Iv) else Iv(other)
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError("Interval denominator contains zero")
        return self * Iv(Fr(1) / o.hi, Fr(1) / o.lo)

    def width(self) -> Fr:
        return self.hi - self.lo

    def intersect(self, other: Iv) -> Iv | None:
        lo = max(self.lo, other.lo)
        hi = min(self.hi, other.hi)
        return Iv(lo, hi) if lo <= hi else None


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_preconditioner_nonsingular(Yr: list[list[float | Fr]]) -> Any:
    rows: list[list[int]] = []
    for row in Yr:
        qs = [Q(x) for x in row]
        den = 1
        for q in qs:
            den = den * q.denominator // math.gcd(den, q.denominator)
        rows.append([int(q * den) for q in qs])
    det = sp.Matrix(rows).det(method="bareiss")
    if det == 0:
        raise ArithmeticError("Singular exact preconditioner")
    return det


_POLYCACHE: dict[tuple[str, tuple[str, ...]], dict[tuple[int, ...], sp.Rational]] = {}


def poly_eval(expr: sp.Expr, varmap: dict[sp.Symbol, Iv]) -> Iv:
    keys = list(varmap.keys())
    key_names = tuple(str(k) for k in keys)
    ck = (sp.srepr(sp.expand(expr)), key_names)
    if ck not in _POLYCACHE:
        poly = sp.Poly(sp.expand(expr), *keys)
        _POLYCACHE[ck] = {
            mon: sp.Rational(coeff) for mon, coeff in poly.as_dict().items()
        }
    total = Iv(Fr(0))
    for mon, coeff in _POLYCACHE[ck].items():
        term = Iv(Q(coeff))
        for v, exp in zip(keys, mon):
            if exp:
                term = term * (varmap[v] ** int(exp))
        total = total + term
    return total


def make_system(kind: int):
    Gam = sp.symbols("Gam")
    if kind == 1:
        A, B, N, mu, ap, am, lam, tau, xi = sp.symbols("A B N mu ap am lam tau xi")
        C = B + N
        D = C + xi
        E = D + 1 - A
        F = 3 + N
        Tp = B + A
        Tm = D + N - A
        phiA = 3 - A - lam - ap * (Tp - A) + am * (Tm - A) - mu * (4 - A)
        phiB = 3 - B - lam - ap * (Tp - B) + am * (Tm - B) - mu * (4 - B)
        phiC = 2 - lam + am * (Tm - C) - mu * (4 - C)
        phiD = 2 - lam + am * (Tm - D) - mu * (4 - D)
        phiE = 4 - E - lam - mu * (4 - E)
        phiF = 4 - F - lam - mu * (4 - F)
        GTp = A * B
        GTm = (
            (Tm * A - A**2 / 2)
            - (Tm * (C - B) - (C**2 - B**2) / 2)
            + (Tm * (Tm - D) - (Tm**2 - D**2) / 2)
        )
        G4 = (
            (4 * A - A**2 / 2)
            - (4 * (C - B) - (C**2 - B**2) / 2)
            + (4 * (E - D) - (E**2 - D**2) / 2)
            - (4 * (4 - F) - (16 - F**2) / 2)
        )
        eqs = [
            phiA - tau,
            phiB + tau,
            phiC + tau,
            phiD - tau,
            phiE - tau,
            phiF + tau,
            GTp - Gam,
            GTm + Gam,
            G4 - Gam,
        ]
        vars_ = [A, B, N, mu, ap, am, lam, tau, xi]
        checks = {
            "A": A,
            "B-A": B - A,
            "N": N,
            "1-A": 1 - A,
            "F-E": F - E,
            "1-N": 1 - N,
            "N-A": N - A,
            "1-B": 1 - B,
            "C-1": C - 1,
            "2-D": 2 - D,
            "E-2": E - 2,
            "1-Tp": 1 - Tp,
            "ap": ap,
            "am": am,
            "mu": mu,
            "1-mu": 1 - mu,
            "mu-am": mu - am,
        }
    elif kind == 2:
        A, B, N, mu, am, lam, tau, xi = sp.symbols("A B N mu am lam tau xi")
        C = B + N
        D = C + xi
        E = D + 1 - A
        F = 3 + N
        Tm = D + N - A

        def phi(h: sp.Expr, K_h: sp.Expr, on: int) -> sp.Expr:
            return K_h - lam + (am * (Tm - h) if on else 0) - mu * (4 - h)

        GTm = (
            (Tm * A - A**2 / 2)
            - (Tm * (C - B) - (C**2 - B**2) / 2)
            + (Tm * (Tm - D) - (Tm**2 - D**2) / 2)
        )
        G4 = (
            (4 * A - A**2 / 2)
            - (4 * (C - B) - (C**2 - B**2) / 2)
            + (4 * (E - D) - (E**2 - D**2) / 2)
            - (4 * (4 - F) - (16 - F**2) / 2)
        )
        eqs = [
            phi(A, 3 - A, 1) - tau,
            phi(B, 3 - B, 1) + tau,
            phi(C, 2, 1) + tau,
            phi(D, 2, 1) - tau,
            phi(E, 4 - E, 0) - tau,
            phi(F, 4 - F, 0) + tau,
            GTm + Gam,
            G4 - Gam,
        ]
        vars_ = [A, B, N, mu, am, lam, tau, xi]
        checks = {
            "A": A,
            "B-A": B - A,
            "N": N,
            "1-A": 1 - A,
            "F-E": F - E,
            "1-N": 1 - N,
            "N-A": N - A,
            "1-B": 1 - B,
            "C-1": C - 1,
            "2-D": 2 - D,
            "E-2": E - 2,
            "1-(B+A)": 1 - (B + A),
            "am": am,
            "mu": mu,
            "1-mu": 1 - mu,
            "mu-am": mu - am,
            "Gam-AB": Gam - A * B,
        }
    elif kind == 3:
        B, N, mu, am, lam, tau, xi = sp.symbols("B N mu am lam tau xi")
        C = B + N
        D = C + xi
        E = D + 1
        F = 3 + N
        Tm = D + N

        def phi(h: sp.Expr, K_h: sp.Expr, on: int) -> sp.Expr:
            return K_h - lam + (am * (Tm - h) if on else 0) - mu * (4 - h)

        GTm = -(Tm * (C - B) - (C**2 - B**2) / 2) + (Tm * (Tm - D) - (Tm**2 - D**2) / 2)
        G4 = (
            -(4 * (C - B) - (C**2 - B**2) / 2)
            + (4 * (E - D) - (E**2 - D**2) / 2)
            - (4 * (4 - F) - (16 - F**2) / 2)
        )
        eqs = [
            phi(B, 3 - B, 1) + tau,
            phi(C, 2, 1) + tau,
            phi(D, 2, 1) - tau,
            phi(E, 4 - E, 0) - tau,
            phi(F, 4 - F, 0) + tau,
            GTm + Gam,
            G4 - Gam,
        ]
        vars_ = [B, N, mu, am, lam, tau, xi]
        phi0 = 3 - lam + am * Tm - 4 * mu
        checks = {
            "B": B,
            "N": N,
            "F-E": F - E,
            "1-N": 1 - N,
            "1-B": 1 - B,
            "C-1": C - 1,
            "2-D": 2 - D,
            "E-2": E - 2,
            "am": am,
            "mu": mu,
            "1-mu": 1 - mu,
            "mu-am": mu - am,
            "tau-phi0": tau - phi0,
            "phi0+tau": phi0 + tau,
        }
    else:
        raise ValueError(f"Unsupported regime kind: {kind}")

    eqs = [sp.expand(e) for e in eqs]
    jac = [[sp.expand(sp.diff(e, v)) for v in vars_] for e in eqs]
    dgam = [sp.expand(sp.diff(e, Gam)) for e in eqs]
    return vars_, Gam, eqs, jac, checks, dgam


SYS = {k: make_system(k) for k in (1, 2, 3)}
LAM = {
    k: (
        sp.lambdify(SYS[k][0] + [SYS[k][1]], SYS[k][2], "numpy"),
        sp.lambdify(SYS[k][0] + [SYS[k][1]], SYS[k][3], "numpy"),
    )
    for k in (1, 2, 3)
}


def numeric_solve(kind: int, center: list[float], gam: float, tol: float = 1e-13) -> np.ndarray:
    f, Jf = LAM[kind]
    z = np.array([float(x) for x in center], dtype=float)
    for _ in range(50):
        fv = np.array(f(*z, float(gam)), dtype=float).ravel()
        if not np.all(np.isfinite(fv)):
            raise RuntimeError(f"Non-finite residual in kind={kind} at gam={gam}")
        if np.max(np.abs(fv)) < tol:
            return z
        J = np.array(Jf(*z, float(gam)), dtype=float)
        if not np.all(np.isfinite(J)) or abs(np.linalg.det(J)) < 1e-18:
            raise RuntimeError(f"Singular/ill-conditioned Jacobian in kind={kind} at gam={gam}")
        z = z + np.linalg.solve(J, -fv)
    fv = np.array(f(*z, float(gam)), dtype=float).ravel()
    if np.max(np.abs(fv)) >= tol:
        raise RuntimeError(f"Newton failed to converge for kind={kind} at gam={gam}: max|F|={np.max(np.abs(fv))}")
    return z


def deriv_numeric(kind: int, z: np.ndarray, gam: float) -> np.ndarray:
    _, Jf = LAM[kind]
    vars_, Gam, eqs, _, _, dgam = SYS[kind]
    _ = (vars_, Gam, eqs)
    rhs = np.array([-float(sp.N(dg)) for dg in dgam], dtype=float)
    J = np.array(Jf(*z, float(gam)), dtype=float)
    return np.linalg.solve(J, rhs)


def krawczyk(
    kind: int,
    center: list[Any],
    radii: list[Any],
    gam_lo: Any,
    gam_hi: Any,
    preconditioner: list[list[Any]] | None = None,
):
    vars_, Gam, eqs, jac, checks, _ = SYS[kind]
    n = len(vars_)
    c = [Q(x) for x in center]
    r = [Q(x) for x in radii]
    if len(c) != n or len(r) != n:
        raise ValueError(f"Dimension mismatch for kind={kind}: expected {n}")

    box = [Iv(c[i] - r[i], c[i] + r[i]) for i in range(n)]
    gam_iv = Iv(gam_lo, gam_hi)

    if preconditioner is None:
        z = numeric_solve(kind, [float(x) for x in c], float((gam_iv.lo + gam_iv.hi) / 2))
        Jf = LAM[kind][1]
        J = np.array(Jf(*z, float((gam_iv.lo + gam_iv.hi) / 2)), dtype=float)
        Y = np.linalg.inv(J)
        Yr = [[Q(Y[i, j]) for j in range(n)] for i in range(n)]
    else:
        Yr = [[obj_to_frac(v) for v in row] for row in preconditioner]

    verify_preconditioner_nonsingular(Yr)

    varmap = {v: Iv(c[i]) for i, v in enumerate(vars_)}
    varmap[Gam] = gam_iv
    Fc = [poly_eval(e, varmap) for e in eqs]

    varmap2 = {v: box[i] for i, v in enumerate(vars_)}
    varmap2[Gam] = gam_iv
    Jiv = [[poly_eval(jac[i][j], varmap2) for j in range(n)] for i in range(n)]

    K: list[Iv] = []
    for i in range(n):
        s = Iv(c[i])
        for j in range(n):
            s = s - Iv(Yr[i][j]) * Fc[j]
        for j in range(n):
            mij = Iv(Fr(1 if i == j else 0))
            for k in range(n):
                mij = mij - Iv(Yr[i][k]) * Jiv[k][j]
            s = s + mij * Iv(-r[j], r[j])
        K.append(s)

    ok = all(K[i].lo > box[i].lo and K[i].hi < box[i].hi for i in range(n))
    margin = min(min(K[i].lo - box[i].lo, box[i].hi - K[i].hi) for i in range(n))
    inter = [K[i].intersect(box[i]) for i in range(n)]

    chk: dict[str, Fr] = {}
    if all(x is not None for x in inter):
        vm = {v: inter[i] for i, v in enumerate(vars_)}
        vm[Gam] = gam_iv
        for name, expr in checks.items():
            chk[name] = poly_eval(expr, vm).lo

    return ok, margin, chk, box, K, Yr, Jiv


def segment(
    kind: int,
    g0: float,
    g1: float,
    guess: list[float],
    skip_checks: tuple[str, ...] = (),
):
    gm = (g0 + g1) / 2.0
    z = numeric_solve(kind, guess, gm)
    dzs = [deriv_numeric(kind, numeric_solve(kind, z, g), g) for g in (g0, gm, g1)]
    dz = [max(abs(dzs[k][i]) for k in range(3)) for i in range(len(z))]
    width = g1 - g0

    for scale in (1.0, 1.2, 1.5, 2.0, 3.0):
        radii = [round(max(float(dz[i]) * width * scale, 1.5 * width, 2e-7), 12) for i in range(len(z))]
        center = [round(float(x), 12) for x in z]
        ok, margin, chk, box, K, Yr, Jiv = krawczyk(kind, center, radii, g0, g1)
        if not ok:
            continue
        bad = {k: v for k, v in chk.items() if v < 0 and k not in skip_checks}
        if bad:
            continue
        rec = {
            "kind": kind,
            "gam": [g0, g1],
            "center": center,
            "radii": radii,
            "margin": frac_to_obj(margin),
            "margin_float": float(margin),
            "checks": {k: frac_to_obj(v) for k, v in chk.items()},
            "checks_float": {k: float(v) for k, v in chk.items()},
            "kbox_exact": [[frac_to_obj(K[i].lo), frac_to_obj(K[i].hi)] for i in range(len(z))],
            "kbox": [[float(K[i].lo), float(K[i].hi)] for i in range(len(z))],
            "preconditioner_exact": [[frac_to_obj(v) for v in row] for row in Yr],
        }
        return rec, z, (box, Yr, Jiv)
    return None, z, None


def run_range(
    kind: int,
    g_start: float,
    g_end: float,
    width: float,
    guess: list[float],
    skip_first: tuple[str, ...] = (),
    skip_last: tuple[str, ...] = (),
):
    recs: list[dict[str, Any]] = []
    g = g_start
    z = list(guess)
    while g < g_end - 1e-15:
        g1 = min(g + width, g_end)
        tries = 0
        while True:
            # Endpoint exemptions apply only to an interval that actually
            # reaches g_end. Recompute after every retry subdivision.
            skip = set()
            if not recs:
                skip.update(skip_first)
            if g1 >= g_end - 1e-15:
                skip.update(skip_last)

            rec, znew, _ = segment(kind, g, g1, z, skip_checks=tuple(skip))
            if rec is not None:
                break
            if tries >= 8:
                break
            g1 = g + (g1 - g) / 2.0
            tries += 1

        if rec is None:
            print(f"FAIL kind={kind} [{g}, {g1}]", flush=True)
            return recs, z, False
        rec["skipped"] = sorted(skip)
        recs.append(rec)
        z = [float(x) for x in numeric_solve(kind, znew, g1)]
        g = g1
    return recs, z, True


def main() -> None:
    parser = argparse.ArgumentParser(description="Certify Regimes I-III Krawczyk tubes.")
    parser.add_argument("--out", type=Path, default=Path("/mnt/data/krawczyk_all.json"))
    args = parser.parse_args()

    t0 = time.time()
    guess1 = [0.2385, 0.6885, 0.8110, 0.9999, 0.8720, 0.8722, 0.0001, 0.0001, 0.001]
    # Endpoint events and their one-sided derivative bridges are certified
    # by certify_endpoint_signs.py. Keep a one-ULP overlap with those bridges
    # so this interior tube cannot leave a floating-point boundary gap.
    g1_start = math.nextafter(0.164126594922, -math.inf)
    g1_end = math.nextafter(0.186974190574, math.inf)
    r1, _, ok1 = run_range(1, g1_start, g1_end, 0.001, guess1)

    guess2 = [0.297887002375, 0.627701743224, 0.761013944561, 0.872935913408, 0.383722464119, 0.114599011769, 0.084232466926, 0.344358754031]
    g2_start = math.nextafter(0.186994190774, -math.inf)
    # The existing II/III transition derivative certificates include the
    # event box and a one-sided 1e-5 bridge. Use one-ULP overlaps here too.
    g2_end = math.nextafter(0.388111647282, math.inf)
    r2, _, ok2 = run_range(2, g2_start, g2_end, 0.002, guess2)

    guess3 = [0.734659315598, 0.432854410193, 0.645292794233, 0.032290643503, 0.343326414964, 0.142155787541, 0.463801920994]
    g3_start = math.nextafter(0.388131647482, -math.inf)
    g3_end = math.nextafter(0.389316211292, math.inf)
    r3, _, ok3 = run_range(3, g3_start, g3_end, 0.0001, guess3)

    all_records = r1 + r2 + r3
    skipped = [
        {"kind": rec["kind"], "gam": rec["gam"], "skipped": rec.get("skipped", [])}
        for rec in all_records if rec.get("skipped")
    ]
    if skipped:
        raise ArithmeticError(f"endpoint sign checks were skipped: {skipped}")

    bundle = {
        "ok": {"I": ok1, "II": ok2, "III": ok3},
        "skipped_checks": [],
        "elapsed_seconds": round(time.time() - t0, 3),
        "I": r1,
        "II": r2,
        "III": r3,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8") as f:
        json.dump(bundle, f, indent=1)

    manifest = {"output": str(args.out), "sha256": sha256_file(args.out)}
    print(json.dumps(manifest, indent=2))
    if not (ok1 and ok2 and ok3):
        raise SystemExit(1)


if __name__ == "__main__":
    main()

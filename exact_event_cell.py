"""Exact-rational event-cell generator for fixed-coefficient, affine-load plasticity.

Stress convention: s(t,p) = g0 + t*v - Q*p, with symmetric Q.
The routine enumerates a prescribed sequence of single-coordinate yield events.
It returns affine event times, affine end-state map, and closed polyhedral
validity inequalities. Strict uniqueness is represented by a caller-supplied
positive event slack; no floating-point arithmetic is used.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from typing import Iterable, Sequence


def q(x):
    return x if isinstance(x, F) else F(x)


@dataclass(frozen=True)
class Aff:
    """Affine scalar c + a.p, with rational coefficients."""
    c: F
    a: tuple

    def __post_init__(self):
        object.__setattr__(self, "c", q(self.c))
        object.__setattr__(self, "a", tuple(q(x) for x in self.a))

    def _check(self, other):
        if len(self.a) != len(other.a):
            raise ValueError("affine dimension mismatch")

    def __add__(self, other):
        if not isinstance(other, Aff):
            other = const(other, len(self.a))
        self._check(other)
        return Aff(self.c + other.c, tuple(x+y for x,y in zip(self.a, other.a)))

    __radd__ = __add__

    def __neg__(self):
        return Aff(-self.c, tuple(-x for x in self.a))

    def __sub__(self, other):
        return self + (-other if isinstance(other, Aff) else -q(other))

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, scalar):
        scalar = q(scalar)
        return Aff(self.c*scalar, tuple(scalar*x for x in self.a))

    __rmul__ = __mul__

    def __truediv__(self, scalar):
        scalar = q(scalar)
        if scalar == 0:
            raise ZeroDivisionError
        return self * (1/scalar)

    def at(self, p):
        return self.c + sum(x*q(y) for x,y in zip(self.a,p))


def const(x, n):
    return Aff(q(x), (F(0),)*n)


def variable(i, n):
    return Aff(F(0), tuple(F(1) if j == i else F(0) for j in range(n)))


@dataclass(frozen=True)
class Inequality:
    """a.p <= b, with exact rational data."""
    a: tuple
    b: F
    label: str

    def holds(self, p):
        return sum(x*q(y) for x,y in zip(self.a,p)) <= self.b


def le_zero(expr: Aff, label: str) -> Inequality:
    return Inequality(expr.a, -expr.c, label)


def ge_zero(expr: Aff, label: str) -> Inequality:
    return le_zero(-expr, label)


def matvec(Q, x):
    return [sum(q(Q[i][j])*x[j] for j in range(len(x))) for i in range(len(Q))]


def solve_exact(A, b):
    """Gauss-Jordan solve; raises ValueError for singular active blocks."""
    n = len(A)
    M = [[q(A[i][j]) for j in range(n)] + [q(b[i])] for i in range(n)]
    for k in range(n):
        pivot = next((i for i in range(k,n) if M[i][k] != 0), None)
        if pivot is None:
            raise ValueError("singular Q_YY active block")
        M[k], M[pivot] = M[pivot], M[k]
        z = M[k][k]
        M[k] = [v/z for v in M[k]]
        for i in range(n):
            if i != k:
                z = M[i][k]
                M[i] = [M[i][j]-z*M[k][j] for j in range(n+1)]
    return [M[i][-1] for i in range(n)]


def solve_matrix(A, rhs_columns):
    return [solve_exact(A, col) for col in rhs_columns]


def generate_event_path(Q, g0, v, radii, events, event_slack=0):
    """Build exact affine event path for a prescribed single-yield sequence.

    Args:
      Q: n x n rational stiffness/redistribution matrix.
      g0, v: rational vectors in s(t,p)=g0+t*v-Qp.
      radii: positive rational yield limits.
      events: [(index, sign), ...], distinct indices; signs are +/-1.
      event_slack: nonnegative rational gap imposed at each event against
        every other still-elastic coordinate. Zero permits ties.

    Returns a dict with event_times, end_map (M,b), inequalities, and
    per-event active-set rates. Raises ValueError on invalid rate signs,
    singular active blocks, repeated coordinates, or unsupported sequence.
    """
    n = len(Q)
    if len(g0)!=n or len(v)!=n or len(radii)!=n or not events:
        raise ValueError("inconsistent dimensions or empty event sequence")
    if len({i for i,_ in events}) != len(events):
        raise ValueError("this routine requires distinct single-yield events")
    if any(len(row)!=n for row in Q):
        raise ValueError("Q must be square")
    g0, v, radii = [q(x) for x in g0], [q(x) for x in v], [q(x) for x in radii]
    slack = q(event_slack)
    if slack < 0 or any(r <= 0 for r in radii):
        raise ValueError("slack must be nonnegative and radii positive")

    p = [variable(i,n) for i in range(n)]
    p_start = p[:]
    s0 = [const(g0[i],n)-sum((q(Q[i][j])*p[j] for j in range(n)), const(0,n))
          for i in range(n)]
    inequalities = []
    # Initial elastic admissibility.
    for j in range(n):
        inequalities += [le_zero(s0[j]-radii[j], f"start upper stress {j}"),
                         le_zero(-s0[j]-radii[j], f"start lower stress {j}")]

    Y, signs, times, rates = [], [], [], []
    t_prev = const(0,n)
    s_at_prev = s0[:]
    for e,(i,sigma) in enumerate(events):
        if i < 0 or i >= n or sigma not in (-1,1):
            raise ValueError("event must be (valid index, +/-1)")
        if i in Y:
            raise ValueError("coordinate yields more than once in this monotone path")

        if not Y:
            stress_rate = list(v)
        else:
            # Existing yielded coordinates follow consistency; elastic N stress
            # rates are v_N - Q_NY u_Y.
            Yidx = Y[:]
            QYY = [[q(Q[a][b]) for b in Yidx] for a in Yidx]
            uY = solve_exact(QYY, [v[a] for a in Yidx])
            stress_rate = [q(v[j])-sum(q(Q[j][a])*uY[k] for k,a in enumerate(Yidx))
                           for j in range(n)]
            for a in Yidx:
                stress_rate[a] = F(0)
            rates.append((tuple(Yidx),tuple(uY),tuple(stress_rate)))

        denom = sigma*stress_rate[i]
        if denom <= 0:
            raise ValueError(f"event {e} has nonpositive signed stress rate")
        hit = t_prev + (radii[i]-sigma*s_at_prev[i])/denom
        dt = hit-t_prev
        inequalities += [ge_zero(dt, f"event {e} after previous event"),
                         le_zero(hit-1, f"event {e} before segment end")]

        # Every still-elastic non-event coordinate stays within its bounds
        # through this event. Affine-in-time stress means endpoints suffice.
        for j in range(n):
            if j == i or j in Y:
                continue
            for tau in (-1,1):
                inequalities.append(le_zero(tau*(s_at_prev[j]+dt*stress_rate[j])
                                            - (radii[j]-slack),
                                            f"event {e} ordering/stress {j}/{tau}"))

        # Update stress at the event for all coordinates.
        s_at_prev = [s_at_prev[j]+dt*stress_rate[j] for j in range(n)]
        # Enforce exact event surface, then solve active consistency map.
        s_at_prev[i] = const(sigma*radii[i],n)
        Y.append(i); signs.append(sigma); times.append(hit)
        QYY = [[q(Q[a][b]) for b in Y] for a in Y]
        event_uY = solve_exact(QYY, [v[a] for a in Y])
        if any(signs[k]*event_uY[k] < 0 for k in range(len(Y))):
            raise ValueError("yielding slip direction reverses on an active-set segment")
        # p_Y = Q_YY^-1 (g0_Y + t v_Y - sigma*r_Y - Q_YN p_N)
        N = [j for j in range(n) if j not in Y]
        rhs_const = [g0[a]-sigma*radii[a] for a,sigma in zip(Y,signs)]
        rhs_aff = []
        for row,a in enumerate(Y):
            coeff = [F(0)]*n
            for j in N:
                coeff[j] = -q(Q[a][j])
            rhs_aff.append(Aff(rhs_const[row], tuple(coeff)))
        # Add t*v_Y to RHS and solve constants and each coefficient.
        rhs_aff = [rhs_aff[k] + hit*v[a] for k,a in enumerate(Y)]
        csol = solve_exact(QYY,[x.c for x in rhs_aff])
        asol_cols = [solve_exact(QYY,[rhs_aff[k].a[j] for k in range(len(Y))]) for j in range(n)]
        pY = [Aff(csol[k],tuple(asol_cols[j][k] for j in range(n))) for k in range(len(Y))]
        for k,a in enumerate(Y):
            p[a] = pY[k]
        # Recompute stresses from exact state at event.
        s_at_prev = [const(g0[j],n)+hit*v[j]
                     -sum((q(Q[j][k])*p[k] for k in range(n)),const(0,n))
                     for j in range(n)]
        s_at_prev[i] = const(sigma*radii[i],n)
        t_prev = hit

    # Complete the segment with the final active set held to t=1.
    Yidx = Y[:]
    QYY = [[q(Q[a][b]) for b in Yidx] for a in Yidx]
    uY = solve_exact(QYY,[v[a] for a in Yidx])
    N = [j for j in range(n) if j not in Yidx]
    final_rates = [q(v[j])-sum(q(Q[j][a])*uY[k] for k,a in enumerate(Yidx))
                   for j in range(n)]
    for k,a in enumerate(Yidx):
        if signs[k]*uY[k] < 0:
            raise ValueError("yielding slip direction reverses")
        rhs = Aff(g0[a]-signs[k]*radii[a],(F(0),)*n) + const(1,n)*v[a]
        rhs = rhs - sum((q(Q[a][j])*p[j] for j in N),const(0,n))
        # Solve all active coordinates simultaneously below.
        p[a] = rhs
    # Non-yielding coordinates must remain within their stress bounds through
    # the segment endpoint; this closes the post-last-event validity interval.
    for j in N:
        s_end = s_at_prev[j] + (const(1,n)-t_prev)*final_rates[j]
        for tau in (-1,1):
            inequalities.append(le_zero(tau*s_end-radii[j],
                                         f"segment-end stress {j}/{tau}"))
    rhs_aff = [Aff(g0[a]-signs[k]*radii[a]+v[a],(F(0),)*n)
               -sum((q(Q[a][j])*p[j] for j in N),const(0,n))
               for k,a in enumerate(Yidx)]
    csol = solve_exact(QYY,[x.c for x in rhs_aff])
    asol_cols = [solve_exact(QYY,[rhs_aff[k].a[j] for k in range(len(Yidx))]) for j in range(n)]
    for k,a in enumerate(Yidx):
        p[a] = Aff(csol[k],tuple(asol_cols[j][k] for j in range(n)))

    # Yielded slip increments must point in the prescribed directions.
    for k,a in enumerate(Yidx):
        inequalities.append(ge_zero(signs[k]*(p[a]-p_start[a]),
                                     f"yield slip increment {a}"))
    M = tuple(tuple(p[i].a[j] for j in range(n)) for i in range(n))
    b = tuple(p[i].c for i in range(n))
    return {"event_times":tuple(times), "end_map":(M,b),
            "inequalities":tuple(inequalities), "active_sets":tuple(Y),
            "rates":tuple(rates)}


def verify_cell(bundle, point):
    return all(ineq.holds(point) for ineq in bundle["inequalities"])

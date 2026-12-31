# hysteresis-gate

Fail-closed gating over history-dependent plasticity.

## Research notes

- [Scalar play: uniform sensitivity and threshold-profile regularity](research/scalar-play-threshold-profile.md)
- [Finite redistribution Neumann gate](research/finite-redistribution-neumann-gate.md)
- [Mechanical redistribution operator audit template](research/mechanical-redistribution-operator-audit-2026-12-28.md)
- [Exact two-bar parallel elastoplastic redistribution benchmark](research/two-bar-parallel-elastoplastic-redistribution-2026-12-28.md)
- [n-bar parallel elastoplastic redistribution theorem](research/n-bar-parallel-elastoplastic-redistribution-2026-12-28.md)
- [Primitive-metric cluster encoding audit](research/primitive-cluster-encoding-audit-2026-12-27.md)
- [Primitive-metric blind spot under a common future branch](research/primitive-metric-common-branch-counterexample-2026-12-27.md)

## Python reference implementation

- [Exact-rational finite redistribution gate](finite_redistribution_gate.py)

## Prescribed yielding-cycle synthesis

- [Prescribed yielding cycles: affine maps, phase polyhedra, and certificate boundaries](research/cycle-map-synthesis.md) — conditional segment-map derivation, event-pattern validity, phase-polyhedron/Farkas synthesis, lifted margin LPs, contraction, finite-horizon bounds, worked boundary case, and open proof obligations.
- [Single-event yielding validity as polyhedral constraints](research/single-event-validity-polyhedralization.md) — derives first-hit times, nonyielding-before-hit constraints, and next-event times as affine functions on fixed-denominator sign cells.
- [Cycle-map phase-region synthesis prototype](cycle_map_synthesis.py) — exploratory SciPy/HiGHS LP layer; not an exact or interval checker.
- [Exact-rational event-cell generator](exact_event_cell.py) — generates affine event times, end-state maps, and closed validity inequalities for prescribed distinct single-yield events under fixed Q and affine loading. This is an algebraic generator, not a full constitutive verifier.
- [Exact event-cell tests](tests/test_exact_event_cell.py) — simultaneous two-event regression and rejection checks for wrong rate signs, singular active blocks, and repeated events.
- [Regression tests](tests/test_cycle_map_synthesis.py) — boundary example, affine composition order, exact-rational dual replay, and seeded low-dimensional SPD cases.
- Exact LP upper-bound witness replay: the verify_exact_upper_bound helper checks integer/Fraction witnesses exactly and rejects floating-point inputs.

The cycle-map module is a Hysteresis Gate research workstream. It does not alter the separate USFO tangent-coercivity theorem. Its current evidence is numerical LP regression; full mechanical event derivation and proof-grade Farkas replay remain open.

## Regression tests

    python -m pip install numpy scipy
    python -m unittest discover -s tests -p 'test_*.py' -v

The exact-rational upper-bound helper is a separate verifier for manually supplied rational witnesses. It is not yet connected to the floating-point solver output or to a constitutive/event-model generator.

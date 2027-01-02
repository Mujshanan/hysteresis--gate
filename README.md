# hysteresis-gate

Fail-closed gating over history-dependent plasticity.

## Research notes

- [Certified forgetting: future-metric summaries and transformation-compatible reuse](research/certified-forgetting-memory-core.md)
- [Portable lower-bound certificates for finite safe-memory labels](research/finite-memory-lower-bound-certificates.md)
- [Independent finite-memory optimality certificate verifier](verify_finite_memory_certificate.py) — fixture: [three-history optimality certificate](examples/three_history_optimality_certificate.json)
- [Finite-memory optimality certificate generator](generate_finite_memory_certificate.py) — emits proof objects that must be independently verified
- [Scalar play: uniform sensitivity and threshold-profile regularity](research/scalar-play-threshold-profile.md)
- [Finite redistribution Neumann gate](research/finite-redistribution-neumann-gate.md)
- [Mechanical redistribution operator audit template](research/mechanical-redistribution-operator-audit-2026-12-28.md)
- [Exact two-bar parallel elastoplastic redistribution benchmark](research/two-bar-parallel-elastoplastic-redistribution-2026-12-28.md)
- [n-bar parallel elastoplastic redistribution theorem](research/n-bar-parallel-elastoplastic-redistribution-2026-12-28.md)
- [Primitive-metric cluster encoding audit](research/primitive-cluster-encoding-audit-2026-12-27.md)
- [Primitive-metric blind spot under a common future branch](research/primitive-metric-common-branch-counterexample-2026-12-27.md)

## Python reference implementations

- [Exact-rational finite redistribution gate](finite_redistribution_gate.py)
- [Exact finite scope-memory hypergraph checker](finite_scope_memory.py) — sample: [three-history hyperedge](examples/three_history_hyperedge.json)

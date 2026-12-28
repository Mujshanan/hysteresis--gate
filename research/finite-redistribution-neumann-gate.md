# Finite redistribution Neumann gate

Date: 2026-12-27

## Result

For a finite index set and a nonnegative redistribution matrix T, assume

$$
T_{ij} \ge 0, \qquad \sum_j T_{ij} \le B < 1.
$$

If a nonnegative increment vector satisfies

$$
0 \le \Delta\sigma_i
\le f_i + \sum_j T_{ij}\Delta\sigma_j,
\qquad 0 \le f_i \le C d_P,
$$

then, with M = max_i Delta sigma_i,

$$
M \le C d_P + BM,
\qquad
\boxed{\|\Delta\sigma\|_\infty \le \frac{C}{1-B}d_P.}
$$

Therefore every exterior site is strictly below its yield margin if

$$
\boxed{\gamma_i > \frac{C}{1-B}d_P
\quad\text{for every inactive site }i.}
$$

The constant-forcing version uses d_P = delta. The site-dependent forcing version only needs f_i <= C d_P.

## Formalization status

The supplied Lean development SeriesClosureGateFin proves the finite maximum argument from the row-sum and nonnegativity hypotheses. evalGate_pass_iff gives exact soundness/completeness of the policy decision relative to the encoded strict exterior-margin predicate. The exterior invariant theorem is conditional on the supplied fixed-point inequality.

This is a subsolution bound. It does not prove existence or uniqueness of an equilibrium/fixed point.

## Python artifact

The repository file finite_redistribution_gate.py implements the gate and invariant checks using fractions.Fraction for exact rational arithmetic. It exposes:

- RawCertParams.validate: dimensions, nonnegativity, and row-sum validation;
- eval_gate: fail-closed PASS/ABSTAIN decision;
- verify_exterior_invariant: constant-forcing fixed-point check;
- verify_primitive_invariant: site-dependent forcing check with f_i <= C d_P.

The checker validates supplied assumptions; it does not derive T, B, or C from a mechanical equilibrium model.

## Scope and open obligations

1. Derive the redistribution operator from a stated mechanical equilibrium model and prove its induced l-infinity row-sum bound.
2. For a specified QoI, derive or refute the primitive-history-to-forcing estimate f_i <= C d_P. In particular, a uniform estimate of this form for strain is **falsified** by the exact aligned-history, common-future-branch counterexample in [primitive-metric-common-branch-counterexample-2026-12-27.md](primitive-metric-common-branch-counterexample-2026-12-27.md): |Delta epsilon| = delta/H while d_P = delta^2/4, so their ratio diverges as delta -> 0. A valid strain theorem therefore needs a stronger history metric/state coordinate or a restricted family.
3. Add a separate pathwise guard for already-active sites. The exterior guard only excludes new activation at inactive sites.
4. For signed redistribution, replace the nonnegative row-sum hypothesis by sum_j |T_ij| <= B and formalize the corresponding absolute-value argument.
5. Compile the Lean source and run Python tests/CI before claiming implementation verification.

## Evidence classification

- Finite nonnegative-matrix amplification: **PROVED mathematically** under the stated hypotheses.
- Strict exterior non-yield implication: **PROVED conditionally** on the fixed-point inequality and strict margin guard.
- Mechanical derivation of T and B: **OPEN**.
- Uniform primitive-metric forcing constant C for strain over the counterexample family: **FALSIFIED**; do not attempt to prove this unrestricted claim.
- Stability of already-active sites: **OPEN / separate obligation**.
- Python regression suite and GitHub Actions: **VERIFIED PASS**; run [#12](https://github.com/Mujshanan/hysteresis-gate/actions/runs/52342324379), head `b0481105c11b16f6c5b97c3d0c6071ecdd2e3968`, ran 20 tests successfully on Python 3.12 after installing NumPy and SymPy.
- Lean compilation/replay for `SeriesClosureGateFin`: **NOT VERIFIED** by that Python workflow.
- The separately uploaded benchmark ZIP was not inspected; no benchmark result is incorporated here.

## Latest fail-closed regression update (2026-12-28)

The checker now catches malformed runtime structures during `eval_gate` validation/evaluation and returns `ABSTAIN` for the tested malformed inputs. The adversarial regression includes `T=None`, `gamma=None`, `active=None`, a matrix row containing `None`, and a `None` row.

- Source hardening: [commit 8d98c5c](https://github.com/Mujshanan/hysteresis-gate/commit/8d98c5c1e3ab0e567f70a2e9c5a171a4fdc9e16c).
- Regression tests: [commit bcde2c1](https://github.com/Mujshanan/hysteresis-gate/commit/bcde2c112177a04f7c91994749bba300e17e75cd).
- GitHub Actions [run #16](https://github.com/Mujshanan/hysteresis-gate/actions/runs/52343381703), head `bcde2c112177a04f7c91994749bba300e17e75cd`: **21 tests passed** on Python 3.12. This is the decisive run containing both the source hardening and its regression tests.
- The earlier run #12 remains evidence for the prior 20-test state; it is superseded for current test-count reporting by run #16.

This verifies fail-closed behavior for the enumerated malformed structures. It does not prove total exception-freedom for every possible hostile Python object or validate any mechanical assumptions.

## Provenance

Repository: [Mujshanan/hysteresis--gate](https://github.com/Mujshanan/hysteresis-gate), branch main.

Implementation: [finite_redistribution_gate.py](https://github.com/Mujshanan/hysteresis--gate/blob/main/finite_redistribution_gate.py).

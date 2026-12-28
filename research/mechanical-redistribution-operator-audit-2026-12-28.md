# Mechanical derivation of a finite redistribution operator: audit template

Date: 2026-12-28

## Purpose and status

This note records the derivation needed to turn the supplied-matrix finite Neumann gate into a mechanics-derived certificate. It is a template for a specified finite-dimensional equilibrium model, not a claim that the current repository has such a model.

**Status: CONDITIONAL DERIVATION FRAMEWORK. No mechanical operator or contraction constant has yet been derived for a concrete structure.**

## 1. Equilibrium and constitutive state

Let the discretized equilibrium equations be
```
R(u,z; f) = 0,
```
where:
- (uin\mathbb R^{n_u}) is the global displacement vector;
- (z\in\mathbb R^{n_z}) collects local history/internal variables;
- (f) is the applied loading;
- (R) is the assembled equilibrium residual.

Let the sitewise quantity of interest be (q=G(u,z;f)\in\mathbb R^m). On a fixed smooth constitutive branch, assume (R) and (G) are differentiable and (R_u) is nonsingular. Linearizing equilibrium gives
[
R_u\,\delta u+R_z\,\delta z+R_f\,\delta f=0,
]
hence
[
\delta u=-R_u^{-1}(R_z\delta z+R_f\delta f).
]
Therefore
[
\delta q=
(G_z-G_uR_u^{-1}R_z)\delta z
+(G_f-G_uR_u^{-1}R_f)\delta f.
]
The history-to-output Schur sensitivity is
[
S:=G_z-G_uR_u^{-1}R_z.
]
This is the first model-derived object to compute and enclose.

## 2. From Schur sensitivity to a redistribution matrix

The gate needs an inequality for nonnegative sitewise increment magnitudes, not merely a derivative with respect to arbitrary internal variables. A concrete constitutive analysis must supply a map
[
\delta z=L\,\delta q+r,
]
or another explicitly justified relation of the same type, where (L) is a branch-local feedback map and (r) is a forcing/history mismatch.

Substitution gives
[
\delta q=SL\,\delta q+Sr+\text{remainder}.
]
For componentwise magnitudes, a sufficient linear bound is
[
|\delta q|\le |SL|\,|\delta q|+|S|,|r|+|\text{remainder}|.
]
Thus the natural candidate is
[
T:=|SL|,\qquad f:=|S|,|r|+|\text{remainder bound}|.
]
The absolute value is entrywise. This yields a nonnegative matrix even when the physical influence coefficients are signed.

A proof must enclose all entries of (S), (L), and the nonlinear remainder over the full declared admissible state/load box. Pointwise floating-point tangents are not a uniform certificate.

## 3. Contraction obligation

For a finite site set, a sufficient infinity-norm contraction is
[
B:=\max_i\sum_j T_{ij}<1.
]
Then the existing finite Neumann lemma gives
[
\|\delta q\|_\infty\le\frac{\|f\|_\infty}{1-B}
]
whenever the established componentwise subsolution inequality holds.

The strict inequality (B<1) must be certified over the declared domain, not inferred from a nominal tangent. If a sharper weighted norm is needed, provide positive weights (w_i) and certify
[
\max_i\frac{1}{w_i}\sum_jT_{ij}w_j<1.
]
That weighted version requires a corresponding weighted gate/invariant implementation; it is not currently implemented by the repository checker.

## 4. Branch and nonsmoothness guard

The Schur derivation above is local to a fixed differentiable constitutive branch and an invertible equilibrium tangent. At yield events, contact changes, damage activation, snap-through, or loss of tangent nonsingularity, it cannot be continued without additional analysis.

Acceptable routes are:
1. certify a positive distance to every branch/event boundary over the full perturbation tube, so the same branch remains active;
2. partition the domain into finitely many branch regions and certify each region separately, including transitions; or
3. derive a conservative generalized-derivative / one-sided inclusion bound that covers all admissible transitions.

If none is available, the mechanics gate must abstain. A common future branch in the one-dimensional counterexample does not by itself certify branch stability in a coupled structure.

## 5. QoI-specific forcing

The counterexample in [primitive-metric-common-branch-counterexample-2026-12-27.md](primitive-metric-common-branch-counterexample-2026-12-27.md) falsifies a uniform primitive-metric forcing estimate for strain over its stated family. Do not set (f_i\le C d_P) for strain without a different metric or a restricted loading family.

For each QoI, derive its own forcing estimate:
- strain: include the plastic-strain/internal-variable discrepancy explicitly;
- stress: distinguish stress-controlled and displacement-controlled loading;
- displacement/reaction: use the corresponding rows of the equilibrium sensitivity;
- energy/compliance: derive a separate output sensitivity and remainder bound.

The state coordinate must be rich enough to control the selected QoI. For unrestricted one-dimensional isotropic hardening, the counterexample shows that the primitive play distance alone does not control strain; the plastic offset is a necessary coordinate for that particular strain comparison.

## 6. Required concrete model specification

No (T,B,C) should be populated until the following are fixed:

1. Geometry, mesh, boundary conditions, and finite-element / discrete equilibrium equations.
2. Material law, internal variables, hardening/softening law, and exact update algorithm.
3. Load-control type and admissible loading paths, including reversal/event rules.
4. Site definition and the precise increment vector (q).
5. QoI and the history metric used to bound forcing.
6. A compact admissible state/load domain and a branch-stability or event-partition proof.
7. Rational or outward-rounded interval enclosures for (R_u^{-1}), (R_z), (G_u), (G_z), (L), and the nonlinear remainder.
8. A strict row-sum or weighted-norm contraction bound.

## 7. Current evidence classification

- Schur-complement sensitivity formula on a fixed smooth branch: **PROVED algebraically, conditional on differentiability and (R_u) nonsingular**.
- Candidate absolute redistribution matrix (T=|SL|): **CONDITIONAL**, requires a justified feedback relation (delta z=Ldelta q+r) and a bounded remainder.
- Uniform (B<1) for any concrete structure: **OPEN**.
- Primitive-metric strain forcing bound over the counterexample family: **FALSIFIED**.
- Existing exact-rational checker and its finite Neumann implication: **CI VERIFIED** separately; it does not verify this mechanics template.

## Next falsifiable step

Choose one concrete finite-element model and derive its exact discrete (R), constitutive update, and sitewise (q). Then compute the branch-local Schur sensitivity and test whether a uniform interval row-sum bound below one is even plausible. If the absolute row sum is at least one, do not force the current infinity-norm gate; investigate a weighted norm or report the contraction route as unavailable.

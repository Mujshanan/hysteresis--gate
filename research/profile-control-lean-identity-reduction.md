# ProfileControl Lean identity — exact kernel reduction

**Status: mathematical reduction derived; Lean implementation and compilation NOT VERIFIED.**

The current `ProfileControl.lean` stores the identity as a field of `Certificate`. The identity need not be proved by a separate integration-by-parts argument if the state kernel is represented on the common interval `[0,4]`.

## Kernel representation

For (t\in[0,4]), define the hinge kernel
[
H_t(h)=\max(t-h,0).
]
For integrable (u) on ([0,4]), the existing state definition is equivalent to
[
G(u,t)=\int_0^4 H_t(h)u(h)\,dh.
]
This equivalence is the only interval-extension lemma needed: on ([0,t]), (H_t(h)=t-h); on ([t,4]), it is zero. The endpoint overlap is measure-zero.

## Exact dual-kernel identity

Given nonnegative multipliers (a_+,a_-,\mu) and contacts (T_+,T_-\in[0,4]), define
[
\phi(h)=K(h)-a_+H_{T_+}(h)+a_-H_{T_-}(h)-\mu H_4(h).
]
Then pointwise on ([0,4]),
[
\phi(h)+a_+H_{T_+}(h)-a_-H_{T_-}(h)+\mu H_4(h)=K(h).
]
Multiplying by (u(h)), integrating, and using the hinge representation of (G) gives
[
J(u)=\int_0^4\phi(h)u(h)\,dh
+a_+G(u,T_+)-a_-G(u,T_-)+\mu G(u,4).
]
This is an algebraic kernel decomposition. It does not require feasibility; feasibility is needed later for weak duality and the state-bound estimates.

## Lean design change

The current structure permits an arbitrary `phi` and asks for `identity` as a field. Replace that unconstrained field with either:

1. a definition of `phi` from `K`, the multipliers, and the hinge kernels; or
2. a `phi_formula` field asserting the displayed pointwise equality, then derive `identity` as a theorem.

A clean implementation path is:

1. Define `hinge (t h : ℝ) := max (t-h) 0`.
2. Define a common-interval state `GKernel u t := ∫ h in Icc 0 4, hinge t h * u h`.
3. Prove the existing `GOf` equals `GKernel` for (t\in[0,4]) and integrable (u), or switch the internal definition to `GKernel` and separately prove equivalence to the original state.
4. Define `phi` by the exact kernel formula.
5. Prove the identity by integral linearity and the pointwise kernel equation.

The integral proof should use Mathlib's integral add/subtract and constant-multiplication lemmas. Exact theorem names and coercions must be checked against the pinned Mathlib version; none are asserted here as compiled.

## What this closes and what it does not

- It removes the conceptual gap: the certificate identity is reducible to a pointwise kernel equality plus one state-kernel representation lemma.
- It does **not** yet close the Lean obligation. There is no `lean-toolchain`, `lakefile.lean`, `lakefile.toml`, or `lake-manifest.json` in the current GitHub repository, and the Library archive contains no Lake project configuration.
- It does not prove the regime-specific `phi) excess-integrability, pointwise sign, complementarity, or global branch-assembly obligations.

**Disposition:** exact reduction available; Lean implementation NEED PROVING; compilation UNVERIFIED until a pinned Lean/Mathlib project is supplied.

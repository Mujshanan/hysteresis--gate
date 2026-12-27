# Primitive-metric blind spot under a common future branch

Date: 2026-12-27

## Result

A stress-controlled elastic continuation gives an exact rational counterexample to uniform primitive-metric control of a strain QoI, even when both histories follow the same future constitutive branch.

Use one-dimensional isotropic hardening:
```
sigma = E (epsilon - p),   |sigma| <= Y + H kappa,
E,H,Y > 0.
```

For fixed Q > Y and delta > 0, compare the aligned stress histories

- A: 0 -> Q -> -Q -> Q.
- B: 0 -> Q -> -(Q + delta) -> Q.

The common prefix through the reverse excursion to -Q is essential. Comparing A: 0 -> Q directly against B's longer history would not establish the claimed small primitive distance under a common history alignment.

Under stress control, the exact isotropic-hardening update at a prescribed stress s is: if |s| exceeds the current radius R=Y+H kappa, set Delta kappa=(|s|-R)/H and Delta p=sign(s) Delta kappa; otherwise p and kappa are unchanged. This gives

```
(p_A, kappa_A) = ((Q-Y)/H, (Q-Y)/H),
(p_B, kappa_B) = ((Q-Y-delta)/H, (Q-Y+delta)/H).
```

History A reaches -Q exactly at the compressive yield boundary and accumulates no reverse plastic strain there. History B overshoots that boundary by delta and accumulates reverse plastic strain delta/H. Its return to Q is elastic because its final tensile yield radius is Q+delta > Q.

## Primitive distance

Apply the scalar play update
```
alpha_new(h) = median(alpha_old(h), lambda-h, lambda+h)
```
pointwise to the same extrema.

The resulting profiles are

```
alpha_A(h) = (Q-h)_+,

alpha_B(h) = Q-h,       0 <= h <= Q+delta/2,
             h-Q-delta, Q+delta/2 <= h <= Q+delta,
             0,         h >= Q+delta.
```

Their difference is a nonnegative triangular tent of base delta and height delta/2. Therefore

```
d_P = sup_H |integral_0^H (alpha_A-alpha_B) dh|
    = delta^2/4.
```

The exact coefficient uses the stated profile and primitive normalization; the robust scaling is d_P=Theta(delta^2).

## Common future branch and strain discrepancy

Continue both histories under the identical stress-controlled path
```
sigma: Q -> Q-delta/2.
```

A begins at tensile yield and unloads inward; B is strictly inside its yield surface. For every positive unloading increment both states are elastic. Thus

```
epsilon_i = sigma/E + p_i,
|epsilon_A-epsilon_B| = |p_A-p_B| = delta/H.
```

Consequently
```
|Delta epsilon| / d_P = 4/(H delta) -> infinity
as delta -> 0,
```
with E,H,Y,Q fixed. The input-path variation of B is 4Q+2delta, uniformly bounded as delta tends to zero.

## Exact rational witness

Take
```
E=H=10, Y=1, Q=3/2, delta=1/10.
```

Then
```
(p_A,kappa_A) = (1/20,1/20),
(p_B,kappa_B) = (1/25,3/50),
yield radii: 3/2 and 8/5,
sigma_* = 29/20,
epsilon_A = 39/200,
epsilon_B = 37/200,
|Delta epsilon| = 1/100,
d_P = 1/400,
ratio = 4.
```

## Scope and interpretation

- PASS: primitive distance alone has no uniform Lipschitz control of this strain QoI over the stated family, even under a common future elastic branch.
- For strain under this prescribed stress-controlled elastic continuation, p alone is the exact history coordinate because epsilon=sigma/E+p.
- This does not establish failure for stress as a QoI under stress control; stress is prescribed and its discrepancy is zero.
- It does not make p a universal constitutive key. Tensile-plastic stress response uses q_+=kappa-p; compressive-plastic stress response uses q_-=kappa+p. Unrestricted loading generally needs both coordinates plus pathwise branch certification.
- The earlier mixed-control tensile-plastic continuation argument is withdrawn. This aligned-history stress-controlled witness is the retained result.

## Verification status and test scope

The regression suite now independently exercises two update mechanisms rather than only restating the closed-form answers:

1. Exact rational scalar-play median updates along both complete aligned histories, with the primitive area integrated from the resulting piecewise-linear profiles.
2. Exact rational stress-controlled isotropic-hardening updates along both stress paths, followed by the common elastic unloading continuation and endpoint strain comparison.

These are executable finite-witness checks, not a formal proof for all Q, delta, E, H, Y. The family formula and limiting ratio remain proved algebraically in the accompanying derivation. Record local and remote CI results separately; do not infer remote CI success from local tests.

# Primitive-metric blind spot under a common future branch

Date: 2026-12-27

## Result

A stress-controlled elastic continuation gives an exact rational counterexample to uniform primitive-metric control of a strain QoI, even when both histories follow the same future constitutive branch.

Use one-dimensional isotropic hardening:
```
sigma = E (epsilon - p),   |sigma| <= Y + H kappa,
E,H,Y > 0.
```

For fixed Q > Y and delta > 0, define the stress histories

- A: 0 -> Q.
- B: 0 -> Q -> -(Q + delta) -> Q.

The first tensile excursion gives
```
p_A = kappa_A = (Q-Y)/H.
```

The reverse plastic excursion has magnitude delta/H, with negative plastic flow. The return to Q is elastic because the final tensile yield radius is Q+delta > Q. Hence
```
p_B = (Q-Y-delta)/H,
kappa_B = (Q-Y+delta)/H.
```

The corresponding scalar-play profiles are
```
alpha_A(h) = (Q-h)_+,

alpha_B(h) = Q-h,       0 <= h <= Q+delta/2,
             h-Q-delta, Q+delta/2 <= h <= Q+delta,
             0,         h >= Q+delta.
```

Their difference is a nonnegative triangular tent of base delta and height delta/2, so
```
d_P = sup_H |integral_0^H (alpha_A-alpha_B) dh|
    = delta^2/4.
```

Continue both histories under the identical stress-controlled path
```
sigma: Q -> Q-delta/2.
```

For every positive unloading increment, both states are elastic: A unloads inward from its tensile yield surface, while B is already strictly inside its yield surface. On this common elastic branch,
```
epsilon_i = sigma/E + p_i,
|epsilon_A-epsilon_B| = |p_A-p_B| = delta/H.
```

Therefore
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
- The key for strain under this prescribed stress-controlled elastic continuation is p alone, because epsilon=sigma/E+p.
- This does not establish failure for stress as a QoI under stress control; stress is prescribed and its discrepancy is zero.
- It does not make p a universal constitutive key. Tensile-plastic stress response uses q_+=kappa-p; compressive-plastic stress response uses q_-=kappa+p. Unrestricted loading generally needs both coordinates plus pathwise branch certification.
- The earlier mixed-control tensile-plastic continuation argument is withdrawn. This note supersedes it.

## Verification

Exact arithmetic checks:
- internal states and yield radii;
- common elastic continuation and endpoint strains;
- triangular primitive-profile area;
- rational witness ratio;
- family scaling 4/(H delta) for delta = 1/10, 1/100, 1/1000, 1/10000.

The local exact-rational checks passed. Repository test and CI status are recorded separately; do not infer CI success from local arithmetic.

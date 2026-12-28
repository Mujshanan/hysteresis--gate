# n-bar parallel elastoplastic redistribution: exact rank-one theorem

Date: 2026-12-28

## Result

For (n\ge1) axial bars connected in parallel between rigid plates, on a common monotone tensile-plastic branch with positive areas, elastic moduli, and linear isotropic hardening moduli, the branch-local fixed-total-force redistribution matrix is
[
T=\beta w^T,\qquad
w_i=\frac{A_iE_i}{\sum_jA_jE_j},\qquad
\beta_i=\frac{E_i}{E_i+H_i}.
]
It is entrywise nonnegative and
[
\|T\|_\infty=\max_i\beta_i<1.
]
This proves a dimension-independent contraction for this special parallel-bar family.

## Derivation

All bars share axial strain (\epsilon), with
[
\sigma_i=E_i(\epsilon-p_i)=Y_i+H_ip_i.
]
Differentiating on the active tensile-plastic branch gives
[
dp_i=\beta_i d\epsilon+r_i,
\qquad \beta_i=\frac{E_i}{E_i+H_i}.
]
Here (r_i) is the additive local history/update forcing. The fixed-total-force perturbation satisfies
[
0=dF=\sum_iA_iE_i(d\epsilon-dp_i).
]
Writing (K=\sum_iA_iE_i) and (w_i=A_iE_i/K) gives
[
d\epsilon=\sum_iw_idp_i.
]
Substitution yields
[
dp_i=\sum_j\beta_iw_jdp_j+r_i.
]
Therefore (T_{ij}=\beta_iw_j), with
[
\sum_jT_{ij}=\beta_i\sum_jw_j=\beta_i<1.
]
The infinity-norm contraction factor is exactly (B=\max_i\beta_i).

## Exact inverse

Because (T=\beta w^T) has rank one, the Sherman–Morrison identity gives
[
(I-T)^{-1}=I+\frac{\beta w^T}{1-w^T\beta}.
]
The denominator is strictly positive: (w^T\beta\le\max_i\beta_i<1). Thus the inverse exists and is entrywise nonnegative. The usual Neumann bound is
[
\|(I-T)^{-1}\|_\infty\le\frac1{1-B}.
]

## Three-bar exact rational witness

Take
[
A=(1,2,1),\quad E=(6,10,15),\quad H=(6,15,15).
]
Then
[
w=(6/41,20/41,15/41),\qquad
\beta=(1/2,2/5,1/2).
]
The exact redistribution matrix is
[
T=\begin{pmatrix}
3/41&10/41&15/82\\
12/205&8/41&6/41\\
3/41&10/41&15/82
\end{pmatrix}.
]
Its row sums are ((1/2,2/5,1/2)), so (B=1/2). Moreover,
[
w^T\beta=37/82,
]
and
[
(I-T)^{-1}=
\begin{pmatrix}
17/15&4/9&1/3\\
8/75&61/45&4/15\\
2/15&4/9&4/3
\end{pmatrix}.
]
These identities are checked in exact rational arithmetic by `tests/test_n_bar_parallel_redistribution.py`.

## Branch and forcing limitations

This result is branch-local. It assumes each bar remains on the same tensile-plastic branch and that the affine local forcing representation is valid. The contraction does not establish:
- a uniform branch-margin tube for arbitrary signed history perturbations;
- a QoI-specific bound on (r) from a primitive history metric;
- validity at unloading, reverse yield, or active-set transitions;
- a contraction for general frame, truss, continuum, contact, or softening systems.

In particular, the previously established primitive-metric strain counterexample remains in force. The theorem controls (dp) in terms of (r), not strain discrepancy in terms of that primitive metric.

## Evidence classification

- (T=\beta w^T) derivation for the stated (n)-bar model: **PROVED**.
- (B=\max_i\beta_i<1): **PROVED**.
- Sherman–Morrison inverse: **PROVED**.
- Three-bar rational witness: **EXACT-ARITHMETIC TEST ADDED; CI PENDING**.
- Uniform branch-margin certificate: **OPEN**.
- Primitive-metric strain forcing estimate: **FALSIFIED** over the previously specified family.
- Extension to general coupled structures: **OPEN**.

# Two-bar parallel elastoplastic benchmark: exact redistribution derivation

Date: 2026-12-28

## Scope and status

This is a concrete two-site coupled equilibrium benchmark for the finite redistribution gate. It derives an exact nonnegative rational redistribution matrix and a strict contraction bound on a fixed tensile-plastic branch.

**Status:** the finite-dimensional branch-local derivation is **PROVED** under the stated assumptions. The forcing estimate from the primitive metric and the pathwise branch tube for arbitrary histories remain **OPEN**. This model is not a certificate for general finite-element structures.

## 1. Mechanical model

Two axial bars connect the same pair of rigid plates. Thus both bars have common axial strain (\epsilon). Bar (i\in\{1,2\}) has area (A_i>0), elastic modulus (E_i>0), yield stress (Y_i>0), and linear isotropic hardening modulus (H_i>0).

On a monotone tensile-plastic branch:
[
\sigma_i=E_i(\epsilon-p_i),\qquad
\sigma_i=Y_i+H_i p_i.
]
The total force is
[
F=\sum_{i=1}^2 A_i\sigma_i.
]
The perturbation considered below holds total force fixed, (dF=0).

## 2. Local branch tangent

Differentiating the constitutive and consistency equations on the active tensile branch gives
[
d\sigma_i=E_i(d\epsilon-dp_i)=H_i dp_i.
]
Hence
[
dp_i=\beta_i d\epsilon,\qquad
\beta_i=\frac{E_i}{E_i+H_i}\in(0,1).
]

For nearby histories, write the affine local perturbation equation
[
dp_i=\beta_i d\epsilon+r_i.
]
Here (r_i) is an additive local history/update forcing. This equation defines the forcing coordinate used by this benchmark. No estimate of (r_i) by a primitive play metric is assumed.

## 3. Global equilibrium and redistribution

Since (dF=0),
[
0=\sum_i A_i d\sigma_i
=\sum_i A_iE_i(d\epsilon-dp_i).
]
Let
[
K=\sum_i A_iE_i,\qquad w_j=\frac{A_jE_j}{K}.
]
Then (w_j>0), (sum_jw_j=1), and
[
d\epsilon=\sum_jw_jdp_j.
]
Substitute this into the local perturbation equations:
[
dp_i=\sum_j\beta_iw_jdp_j+r_i.
]
Thus
[
dp=Tdp+r,\qquad
\boxed{T_{ij}=\beta_iw_j.}
]
All entries are nonnegative, and
[
\sum_jT_{ij}=\beta_i<1.
]
Therefore
[
\boxed{B=\|T\|_\infty=\max_i\frac{E_i}{E_i+H_i}<1.}
]
For any forcing vector (r), the unique linearized solution is (dp=(I-T)^{-1}r). For nonnegative forcing, the solution is componentwise nonnegative. The Neumann estimate is
[
\|dp\|_\infty\le\frac{\|r\|_\infty}{1-B}.
]

## 4. Exact rational witness

Choose
[
A_1=A_2=1,\quad E_1=10,\ H_1=10,\quad E_2=20,\ H_2=10.
]
Then
[
w=(1/3,2/3),\qquad \beta=(1/2,2/3),
]
so
[
T=\begin{pmatrix}1/6&1/3\\2/9&4/9\end{pmatrix}.
]
The row sums are (1/2) and (2/3), respectively. Hence (B=2/3), and the amplification bound is (3).

Direct exact inversion gives
[
(I-T)^{-1}=\begin{pmatrix}16/7&6/7\\4/7&19/7\end{pmatrix}.
]
All entries and inequalities are rational and can be checked by exact arithmetic.

## 5. What this establishes—and what it does not

Established for this model and branch:
- the equilibrium-induced coupling is rank one;
- the redistribution matrix is entrywise nonnegative;
- positive hardening gives a strict infinity-norm contraction;
- the exact rational example has (B=2/3);
- the finite Neumann amplification bound is (3).

Not established:
1. A bound (\|r\|_\infty\le C d_P). The existing primitive-metric/strain counterexample prevents assuming such a bound without changing the state metric or restricting the family.
2. A uniform branch tube for arbitrary nearby histories. The derivation assumes both bars remain on the same tensile-plastic branch; a certificate must bound distance to yield/unloading boundaries.
3. A general structural result. More complex geometries, nonlocal constraints, contact, softening, and signed feedback can change the matrix and destroy this simple row-sum bound.
4. Stability of already-active sites outside this two-bar branch.

## 6. Exact verification obligations for a production certificate

For a numerical instance, record exact input rationals (A_i,E_i,H_i), compute (w_i,\beta_i,T_{ij}) with rational arithmetic, verify row sums and (B<1), then pass the resulting exact (T,B) to the existing gate checker. Separately certify:
- positive tensile plastic loading margin on the entire perturbation tube;
- the additive forcing bound in a state metric that controls the selected QoI;
- all remainder terms if the update is not exactly affine.

A checker PASS with manually supplied (T,B) is not a derivation. The derivation above is the model-specific evidence that supplies them.

## Next falsifiable target

Replace the two-bar assembly with a three-bar parallel assembly and verify the formula (T=\beta w^T), (B=\max_i\beta_i), and the exact inverse identity. Then add an explicit branch-margin constraint and determine the largest forcing box for which all three bars remain tensile-plastic. Do not promote the primitive-metric forcing claim unless an exact counterexample search or proof resolves it.

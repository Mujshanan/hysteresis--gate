# Prescribed yielding cycles: affine maps, phase polyhedra, and certificate boundaries

**Date:** 31 December 2026  
**Status:** algebraic reduction established conditional on a fixed event/sign pattern; LP prototype implemented; complete mechanical and proof-grade certificate remains **ABSTAIN**.

## 1. Scope and separation

This workstream concerns finite-dimensional, history-dependent elastoplastic updates over one prescribed load cycle. It is adjacent to, but separate from, the USFO retained/complement tangent-coercivity theorem. It does not close that theorem, and the static redistribution gate is not replaced by a cycle-map result.

The key reduction is conditional: once the sequence of yielding sets, signs, and event subsegments is fixed and valid, each segment is affine in the slip state. The cycle is therefore affine. The nontrivial mechanical task is not polyhedral Lyapunov theory by itself; it is deriving and certifying the event pattern, the affine segment maps, and every validity inequality over the claimed phase regions.

The current Python implementation is an exploratory SciPy/HiGHS LP layer. It accepts affine maps and lifted validity/margin LP descriptions as input. It does **not** yet derive all of those objects from a continuous load path or provide exact Farkas replay.

## 2. Segment map under a prescribed yielding pattern

Let the finite active slip vector be $p_A$, with indices partitioned into the yielding set $Y_q$ and the nonyielding set $N_q=A\setminus Y_q$ on segment $q$. The prescribed sign vector is $\sigma_q\in\{-1,+1\}^{Y_q}$. Let the endpoint load be $f_{q+1}$ and write the endpoint consistency/equilibrium equation in the chosen sign convention as

$$
a_{Y_q}(f_{q+1})-Q_{Y_qY_q}p_{Y_q}^+-Q_{Y_qN_q}p_{N_q}-Q_{Y_qI}p_I+G_{Y_q}\eta_I=\sigma_q\odot r_{Y_q}.
$$

If $Q_{Y_qY_q}$ is nonsingular, solve for the yielded coordinates:

$$
p_{Y_q}^+=Q_{Y_qY_q}^{-1}\!\left[a_{Y_q}(f_{q+1})-\sigma_q\odot r_{Y_q}-Q_{Y_qN_q}p_{N_q}-Q_{Y_qI}p_I+G_{Y_q}\eta_I\right].
$$

The nonyielding coordinates remain unchanged, $p_{N_q}^+=p_{N_q}$. If $p_I,\eta_I$ and the load endpoint are fixed data on this segment, this gives

$$
p_A^+=M_qp_A+b_q,
$$

with row blocks

$$
(M_q)_{Y_qY_q}=0,\quad (M_q)_{Y_qN_q}=-Q_{Y_qY_q}^{-1}Q_{Y_qN_q},\quad (M_q)_{N_qY_q}=0,\quad (M_q)_{N_qN_q}=I.
$$

The offset contains the endpoint-load, yield-bound, and fixed-environment terms. If the environment variables are not fixed but are affine functions of the state, they must be retained as additional state coordinates or eliminated with a separately justified affine reduction. If $Q$ is positive definite, every principal block $Q_{YY}$ is positive definite and hence invertible; absent that condition, invertibility must be checked directly.

For consecutive subsegments, composition is exact:

$$
(M_2,b_2)\circ(M_1,b_1)=(M_2M_1,\,M_2b_1+b_2).
$$

For load vertices $f_0,\ldots,f_L=f_0$, the cycle map is

$$
F(p)=Mp+b,\qquad M=M_{L-1}\cdots M_1M_0,
$$

with the offset obtained by the same ordered affine composition. The order is material: the first segment acts first, and its matrix appears rightmost in the final product.

## 3. Pattern validity is a separate theorem premise

A segment formula is valid only on a region $V_q=\{p:H_qp\le h_q\}$ on which the prescribed event sequence actually occurs. The following families of constraints are distinct and should be recorded separately.

1. **Slip direction.** For every yielded coordinate,
   $$\sigma_q\odot(p_{Y_q}^+-p_{Y_q})\ge0.$$
   Since $p^+$ is affine, these are affine inequalities in the segment-start state. They may be weak at a limiting periodic orbit; strict interiority should be required only when the model genuinely needs a strict event separation.
2. **Start admissibility.** The active and protected stresses at the start must lie in their admissible sets. This is not implied by the endpoint consistency equation.
3. **Nonyielding stress.** For $j\in N_q$, enforce $|s_j|\le r_j$ through every affine piece of the segment. Checking the two load-vertex endpoints is sufficient only when the stress is affine on the entire interval, or when a proved rate-sign condition makes the endpoint extremum property valid. With elastic/yielding phase changes, include every event breakpoint and check each affine piece's endpoints.
4. **First-hit/event order.** The prescribed yielded coordinates must hit their bounds in the stated order and before segment end; nonyielding coordinates must not hit earlier. A single-hit time is affine in $p$ only after its denominator/sign is fixed away from zero. If denominators can change sign or vanish, split the parameter/state domain first. The same applies to comparisons of hitting times.
5. **Simultaneous events.** A prescribed simultaneous set of size $m$ generically imposes $m-1$ independent equalities. Unless symmetry or structure forces simultaneity, branch into ordered single-element events rather than silently replacing equalities by tolerances.

The protected-set target margin is not a pattern-validity assumption. It is a conclusion to be optimized and certified separately.

## 4. Polyhedral phase regions and inclusion conditions

Choose one normal template $C$ and phase-specific offsets:

$$
\mathcal P_q=\{p:Cp\le d_q\},\qquad \mathcal P_L=\mathcal P_0.
$$

The required conditions are:

- **Initial containment:** $R_A\subseteq\mathcal P_0$.
- **Pattern validity:** $\mathcal P_q\subseteq V_q$.
- **Phase transition:** $F_q(\mathcal P_q)\subseteq\mathcal P_{q+1}$.
- **Protected margin:** every protected stress functional on every segment/regime is at most $r_i-\gamma_i$ (or a common $r_i-\gamma$).

For a validity facet $h^Tp\le e$, the support problem is

$$
\sup_{Cp\le d_q}h^Tp\le e.
$$

A Farkas multiplier $\lambda\ge0$ with $C^T\lambda=h$ yields the sufficient linear certificate

$$
\lambda^Td_q\le e.
$$

For a destination facet $c_k^Tp\le d_{q+1,k}$, phase inclusion requires

$$
\sup_{Cp\le d_q}c_k^T(M_qp+b_q)\le d_{q+1,k}.
$$

A multiplier $\lambda\ge0$ with $C^T\lambda=M_q^Tc_k$ yields

$$
\lambda^Td_q+c_k^Tb_q\le d_{q+1,k}.
$$

These are LP-dual/Farkas implications. They are valid whenever the multiplier identities and sign conditions are exactly checked. A multiplier returned numerically is not yet an exact certificate: rational reconstruction or interval verification must close $\lambda\ge0$, stationarity, and the right-hand-side inequality.

## 5. Lifted margin LPs

For each protected coordinate $i\in I$ and sign $\tau\in\{-1,+1\}$, maximize $\tau s_i$ over all admissible points within a phase region and across the segment. The lift includes the segment-start state $p$, load parameter $t\in[0,1]$, and segment state $\widetilde p$.

The elastic and yielding parts form a union, not a convex intersection. Solve their LP descriptions separately and take the maximum of their certified upper bounds.

- **Elastic part:** $\widetilde p=p$, $f(t)=(1-t)f_q+tf_{q+1}$, together with elastic admissibility and any elastic-interval restrictions.
- **Yielding part:** $\widetilde p_{N_q}=p_{N_q}$, the yielded stress equations hold at the prescribed signed bound, and $\sigma_q\odot(\widetilde p_{Y_q}-p_{Y_q})\ge0$. Restrict $t$ to the event interval for this subsegment and add all required nonyielding and event-order conditions.

Each regime has the form of a linear program when the stress and state expressions are affine in the lifted variables. For an objective $c^Tx+c_0$, cap $r_i-\gamma_i$, and a dual witness $(\lambda,\mu,\nu)$ for phase-region, fixed inequality, and equality constraints, the resulting offset cut is affine in $d_q$ and $\gamma_i$. Both signs and every protected coordinate must be covered. A single stress value at the phase vertex does not bound the continuous segment maximum.

## 6. Sequential LP synthesis: guarantee and limitation

The prototype fixes a candidate normal pool $C$, initializes offsets containing the supplied initial region, solves current support/margin subproblems, stores their dual multipliers, and updates all phase offsets and margin variables in a master LP. It repeats until a fresh solve at the candidate offsets reports no violation within the configured floating tolerance.

A stored dual multiplier defines a **sufficient** global affine cut because it is a valid upper-bound witness for that support problem. However, storing a finite set of witnesses freezes particular dual representations. This is conservative: it can exclude a feasible polyhedron that might be certified by a different multiplier. A failed or infeasible master problem therefore says only that the selected normal pool, current cuts, and initialization did not succeed. It does not prove that no suitable phase family exists.

The normal pool itself is part of the search design. Coordinate normals alone may produce regions that cross event boundaries; add signed-slip, stress, event-time, and physically relevant $Q$-derived normals where justified. Do not treat center simulation as evidence of validity away from the sampled center. It is only a heuristic for proposing a pattern and adjacent branches.

## 7. Cycle contraction and finite-horizon margin

Suppose the cycle map has a fixed point $p^*=Mp^*+b$. Center the phase-zero region:

$$
\mathcal P-p^*=\{z:Cz\le g\},\qquad g=d_0-Cp^*.
$$

For $0\le\rho<1$, the contraction inclusion is

$$
M(\mathcal P-p^*)\subseteq\rho(\mathcal P-p^*),
$$

which is equivalent facetwise to

$$
\sup_{Cz\le g}c_k^TMz\le\rho g_k\quad\text{for every row }c_k^T\text{ of }C.
$$

For a fixed $\rho$, these are LP support conditions. Bisection in $\rho$ is an outer search; the final reported rate must be rechecked at its *inflated* value. If the phase polyhedron is one-sided and $p^*$ lies on its boundary, this is a directed polyhedral gauge, not necessarily a norm on the ambient space. State the contraction only on the cone/region where the invariant set is defined.

If a stress functional is $s_i(p)=g_i^Tp+c_i$, define the support constant

$$
L_i=\sup_{p\in\mathcal P}|g_i^T(p-p^*)|.
$$

Then at cycle indices $k$,

$$
|s_i(p_k)-s_i(p^*)|\le L_i\rho^k.
$$

For a continuous-cycle peak or a stress depending on phase and segment parameter, $L_i$ must instead bound the maximum of the corresponding lifted stress functionals over **all phases and all segment regimes**. A pointwise phase-zero bound cannot be silently reused for a segment supremum.

The threshold interpretation needs care. Suppose the cycle-peak functional $S_i$ satisfies the **two-sided** estimate

$$
|S_i(p_k)-r_i|\le L_i\rho^k,
$$$

when its value at the fixed cycle is $S_i(p^*)=r_i$. Then

$$
S_i(p_k)\ge r_i-L_i\rho^k.
$$

For a lowered threshold $r_i-\delta$, the condition $L_i\rho^k<\delta$ therefore implies $S_i(p_k)>r_i-\delta$. The index condition

$$
k>\frac{\log(L_i/\delta)}{\log(1/\rho)}
$$

is a **latest-crossing bound**: under the unchanged-pattern and stress-envelope hypotheses, the lowered threshold has been exceeded by cycle $k$. It is not a lower bound on the number of safe cycles. The smallest integer satisfying the strict inequality is $\lfloor \log(L_i/\delta)/\log(1/\rho)\rfloor+1$.

A lower bound on safe cycles needs a lower bound on the stress gap $r_i-S_i(p_j)$ for every $0\le j\le k$, or a direct upper certificate $S_i(p_j)\le r_i-\delta$ for every such index. A contraction upper-deviation bound around a boundary fixed cycle does not provide that. In particular, if the invariant set contains $p^*$ and $S_i(p^*)=r_i$, no positive uniform safe horizon exists after lowering the threshold: the fixed-point initial state already violates the reduced limit at cycle zero.

If the fixed-cycle reserve is positive, write $m_i=r_i-S_i(p^*)>0$. The upper side of the two-sided estimate gives $S_i(p_k)\le S_i(p^*)+L_i\rho^k$. Thus $L_i\rho^k\le m_i-\delta$ certifies that cycle $k$ and all later cycles are below the lowered threshold, provided $m_i>\delta$; the transient cycles before $k$ still require separate checking. A one-sided estimate $S_i(p_k)\le S_i(p^*)+L_i\rho^k$ alone can certify this eventual-safety direction, but it cannot certify threshold crossing.

## 8. Two-slip boundary regression

The prescribed up/down maps are

$$
M_{\rm up}=\begin{pmatrix}0&-1/2\\0&1\end{pmatrix},\quad b_{\rm up}=(-1,0)^T,
\qquad
M_{\rm down}=\begin{pmatrix}1&0\\-1/2&0\end{pmatrix},\quad b_{\rm down}=(0,1)^T.
$$

Their cycle is

$$
M=\begin{pmatrix}0&-1/2\\0&1/4\end{pmatrix},\qquad b=(-1,3/2)^T,
\qquad p^*=(-2,2)^T.
$$

The trough phase includes the validity facets

$$
p_1+\tfrac12p_2\le-1,\qquad \tfrac12p_1+p_2\le1,
$$
with the coordinate bounds $-p_1\le3$ and $2\le p_2\le5/2$. The peak phase is the image under the up map, a segment on $p_1+\tfrac12p_2=-1$ with $2\le p_2\le5/2$.

With deviations $\varepsilon_1=-2-p_1\in[0,1]$ and $\varepsilon_2=p_2-2\in[0,1/2]$, the cycle acts as

$$
\varepsilon_1'=\tfrac12\varepsilon_2,\qquad
\varepsilon_2'=\tfrac14\varepsilon_2.
$$

The asymmetric gauge contracts at $\rho=1/4$. The protected peak stress bound has $L=1/16$ and hence transient gap at most $4^{-k}/16$. Its fixed-cycle reserve is zero; therefore this example establishes a finite-horizon decay envelope but does not give a strictly positive infinite-horizon protected margin at the fixed cycle.

## 9. Prototype evidence

The implementation is `cycle_map_synthesis.py`; setup and commands are recorded in the repository root `README.md`. It contains affine-map composition, a shared-normal phase-region LP synthesis loop, lifted margin LP interface, a floating dual-residual diagnostic, fixed-point computation, contraction bisection, support constants, the two-slip regression, and random two-dimensional SPD-coupling tests.

Recorded development run: the boundary example recovered the displayed $M,b,p^*$, $\rho=0.2500001$ (a numerical inflation of the exact $1/4$), $L=0.0625$, and $\gamma=0$. The random one-coordinate-yield SPD suite passed 30/30 trials for seed `20261231`. These are numerical regression and stress tests for the supplied affine/LP layer; they are not interval or exact-arithmetic proofs and do not validate load-event derivation.

A small deterministic unittest suite covers the two-slip example, affine-composition order, and three seeded SPD trials. It is regression coverage, not independent proof evidence.

## 10. Closure register

### Established conditionally / algebraically

- Given a fixed yielding set and sign, a nonsingular $Q_{YY}$, and fixed external/environment variables, the endpoint slip update is affine with the displayed block rows.
- Ordered composition of affine subsegments yields the cycle map.
- Phase, validity, and margin inclusions reduce to LP support problems for a fixed template and affine lifted regimes.
- A valid Farkas multiplier gives a sufficient facet inequality.
- A fixed point plus a checked polyhedral inclusion yields the stated contraction on that region.

### Implemented but not proof-grade

- Numerical support LP solves and floating dual residual checks.
- Offset master LP and cut-generation loop.
- Fixed-point solve and bisection contraction report.
- Two-slip and low-dimensional SPD regression examples.

### Still open before a physical PASS

1. Derive $a(f)$ and all segment stress maps from the selected constitutive/equilibrium model, with sign conventions and state variables fixed.
2. Certify $Q_{YY}$ invertibility/conditioning on every claimed parameter cell.
3. Derive exact event-time and first-hit-order inequalities; partition whenever denominators or event order can change.
4. Cover start-stress, nonyielding-stress and breakpoint constraints on every continuous segment.
5. Validate simultaneous-event strata or enumerate the corresponding event orderings.
6. Upgrade all support/margin/inclusion duals to rational or outward-rounded interval Farkas certificates. A floating tolerance is not a proof.
7. Certify the fixed point and contraction rate (including the final inflated rate) exactly or with validated intervals.
8. Prove that the continuous-cycle margin envelope $L_i$ covers every phase and every segment parameter, not only cycle samples.
9. Handle sign-pattern changes under perturbations and after many cycles; certify invariant regions or an explicit finite pattern schedule.
10. Add adversarial tests for rank changes, event ties, nearly singular $Q_{YY}$, nonyielding bound crossings, and invalid sign patterns.

**Disposition:** the affine reduction is a valid conditional theorem. The current solver is a useful synthesis prototype. Full path/pattern validity, exact checker replay, and physical realization are unclosed; production stability status remains **ABSTAIN**.

## Addendum: cycle-peak pullback and threshold direction

Let the prefix map from phase zero to phase $q$ be $p_q=A_qp_0+c_q$, where $A_0=I$, $c_0=0$, $A_{q+1}=M_qA_q$, and $c_{q+1}=M_qc_q+b_q$. On a fixed affine event piece, let a candidate signed stress be $\tau s_{i,q,j}(p_q)=g_{i,q,j}^Tp_q+\beta_{i,q,j}$, where $j$ indexes every segment endpoint or event breakpoint needed to capture the piecewise-affine segment maximum. Pulling this form back to phase zero gives

$$
\ell_{i,q,j}=A_q^Tg_{i,q,j},\qquad
\alpha_{i,q,j}=g_{i,q,j}^Tc_q+\beta_{i,q,j}.
$$

Thus the whole-cycle peak is the finite maximum
$\Phi_i(p_0)=\max_{q,j}(\ell_{i,q,j}^Tp_0+\alpha_{i,q,j})$, provided the stress is affine on the listed pieces and every breakpoint is included. If the segment stress is not piecewise affine, replace this finite list by a validated lifted/Taylor bound.

For $p_0\in\mathcal P_0$ and a cycle contraction
$F^k(\mathcal P_0)\subseteq p^*+\rho^k(\mathcal P_0-p^*)$, define

$$
L_i=\max_{q,j}\sup_{p\in\mathcal P_0}
|\ell_{i,q,j}^T(p-p^*)|.
$$

Since the maximum of finitely many affine functions is Lipschitz with the maximum of their individual support bounds,

$$
|\Phi_i(F^k(p_0))-\Phi_i(p^*)|\le L_i\rho^k.
$$

This is the cycle-peak form of the margin envelope. It makes explicit why $L_i$ must include every phase, event piece, and stress sign.

Now suppose $\Phi_i(p^*)=r_i$ and the yield threshold is reduced to $r_i-\delta$. The two-sided estimate implies

$$
\Phi_i(F^k(p_0))\ge r_i-L_i\rho^k.
$$

Consequently, $L_i\rho^k<\delta$ proves that the reduced threshold is exceeded **by** cycle $k. Equivalently, $k>\log(L_i/\delta)/\log(1/\rho)$ is a latest-crossing bound under the unchanged-pattern and peak-envelope assumptions. It is not a lower bound on safe cycles, nor does it identify the exact first crossing without additional monotonicity/event information. If $\mathcal P_0$ contains $p^*$, a uniform safe-horizon claim for the reduced threshold is impossible in this boundary case: the initial state $p_0=p^*$ already has peak $r_i$.

For a positive fixed-cycle reserve $m_i=r_i-\Phi_i(p^*)>0$, the upper half of the same estimate gives eventual safety: if $m_i>\delta$ and $L_i\rho^k\le m_i-\delta$, then cycle $k$ and every later cycle satisfy the reduced threshold. Earlier transient cycles must still be checked separately. A lower bound on the number of safe cycles requires direct bounds for every earlier cycle, or a certified lower bound on the stress gap; contraction toward a boundary peak cannot supply it.


## Exact rational dual replay helper

The prototype now includes verify_exact_upper_bound, a solver-independent verifier for an LP upper-bound witness supplied with integer or Fraction data. It checks all inequality multiplier signs, exact stationarity across source/fixed/equality rows, and the exact dual objective bound against the requested cap. Equality multipliers are unrestricted. Floating-point values are rejected, so HiGHS marginals cannot be passed through and mislabelled as an exact proof.

This helper verifies a sufficient dual upper bound; it does not prove primal feasibility, dual optimality, or the physical correctness of the LP model. It is not yet wired to a rationalized constitutive/event LP generator. The regression suite tests accepted rational witnesses and rejects negative multipliers, stationarity errors, and floating inputs. Physical cycle certification therefore remains **ABSTAIN**.


## Conditional certificate-to-trajectory theorem

Let the phase state be in $\mathbb R^n$. For each $q=0,\ldots,L-1$, let $\Psi_q(p)=M_qp+b_q$ be the endpoint map and let $\Gamma_q(t,p)$ denote the actual state path on that segment, including all internal elastic/yielding subsegments. Let $\mathcal P_L=\mathcal P_0$.

Assume:

1. The initial set satisfies $R\subseteq\mathcal P_0$.
2. For every $q$, every $p\in\mathcal P_q$ is in a **full-segment validity set** $V_q$: the constitutive path exists, the designated sign pattern and first-hit order are followed, start stresses are admissible, and all nonyielding stress constraints hold at every required breakpoint. The actual endpoint is $\Gamma_q(1,p)=\Psi_q(p)$.
3. Phase inclusion holds: $\Psi_q(\mathcal P_q)\subseteq\mathcal P_{q+1}$.
4. For every protected index $i$, both signs $\tau=\pm1$, every $p\in\mathcal P_q$, and every time/regime on the segment,
   $$
   \tau s_i(\Gamma_q(t,p))\le r_i-\gamma_i.
   $$

Then every trajectory starting in $R$ follows the prescribed phase pattern cycle after cycle, its phase-$q$ states remain in $\mathcal P_q$, and every protected stress remains below its threshold by at least $\gamma_i$. The proof is induction over $q$ and then over cycles: initial containment starts the induction; full-segment validity identifies the actual endpoint with $\Psi_q$; phase inclusion places that endpoint in the next phase region; the lifted margin premise controls every point of the segment. This theorem is conditional on the validity premises. Endpoint-map inclusion alone does not prove that the constitutive evolution follows the prescribed event pattern.

If, in addition, the cycle map $F=\Psi_{L-1}\circ\cdots\circ\Psi_0$ has a fixed point $p^*\in\mathcal P_0$ and
$$
F(\mathcal P_0)\subseteq p^*+\rho(\mathcal P_0-p^*),\qquad 0\le\rho<1,
$$
then cycle-start deviations contract by $\rho^k$. Pulling each affine segment-stress candidate back through its prefix maps gives the cycle-peak bound in the preceding addendum. The contraction is an additional conclusion; it is not needed for invariance or the phase-wise margin theorem.

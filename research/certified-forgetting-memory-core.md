# Certified Forgetting: Future-Metric Summaries and Transformation-Compatible Reuse

**Status:** Research specification and paper-level derivations consolidated 2027-01-01. This document is not a Lean verification report or a completed mechanical benchmark.

## Scope and ownership

This repository owns the **memory component** of Certified Forgetting Under Transformation: future-response metrics, admissibility-preserving summaries, summary-width bounds, transformation-compatible reuse, and the NAFEMS memory benchmark.

It does not own the complete nonlinear truss stability theorem or the TA lifecycle integration. Those require separate mechanical and lifecycle owners/interfaces. REV/LOCK remains an algebraic precedence component, not a complete cache key.

## 1. Futures, not snapshots

A future experiment is a complete lifecycle sequence followed by a QoI query:

\[
e=(T_1,\ldots,T_n,q).
\]

For history \(h\), let \(\mathcal A(h)\) be the set of declared experiments admissible from \(h\). An experiment is admissible only if every intermediate transformation is defined, every intermediate state is valid, and the final query is defined.

Define the extended future distance

\[
d_{\mathcal F,\Phi}(h_1,h_2)=
\begin{cases}
\sup_{e\in\mathcal A(h_1)}
|\Phi_e(h_1)-\Phi_e(h_2)|,
&\mathcal A(h_1)=\mathcal A(h_2),\\
+\infty,&\mathcal A(h_1)\ne\mathcal A(h_2).
\end{cases}
\]

The empty common future set has response supremum zero, but it is not a useful operational guarantee by itself. Domain mismatch is a logical obligation, not a finite numerical error.

If future interventions depend on observations, the future object must be a policy, not just a fixed sequence.

## 2. Admissibility-constrained summary width

For continuous \(K:\mathcal H\to\mathbb R^q\), define

\[
W(K)=\sup_{z\in K(\mathcal H)}
\operatorname{diam}_{d_{\mathcal F,\Phi}}K^{-1}(z).
\]

A summary is safe at tolerance \(\tau\) when

\[
K(h_1)=K(h_2)\Longrightarrow
\begin{cases}
\mathcal A(h_1)=\mathcal A(h_2),\\
\sup_{e\in\mathcal A(h_1)}
|\Phi_e(h_1)-\Phi_e(h_2)|\le\tau.
\end{cases}
\]

The infimal width and attained minimum dimension are different:

\[
\varepsilon_q^A=
\inf_{\substack{K\in C(\mathcal H,\mathbb R^q)\\K\text{ preserves }\mathcal A}}W(K),
\]

\[
q_A^*(\tau)=
\min\{q:\exists K\in C(\mathcal H,\mathbb R^q),\
K\text{ preserves }\mathcal A,\ W(K)\le\tau\}.
\]

Do not infer attainment from \(\varepsilon_q^A\le\tau\).

Exact future equivalence is equality of complete future signatures (admissible-future set plus all admissible responses). A safe summary may distinguish histories that are exactly future-equivalent; faithful encoding of the quotient is a stronger, separate requirement.

## 3. Established abstract derivations (conditional on stated assumptions)

### Linear Euclidean response theorem

For \(\mathcal H=B^N\), response signature \(F(h)=Sh\), and future distance \(d(h_1,h_2)=\|S(h_1-h_2)\|_2\), let \(\sigma_j\) be the ordered singular values of \(S\), padded by zeros. Then

\[
\varepsilon_q^*=2\sigma_{q+1}.
\]

The upper bound is attained by the first \(q\) right-singular coordinates. The lower bound follows from Borsuk–Ulam on the sphere in the first \(q+1\) right-singular directions. Thus

\[
q_{\min}(\tau)=\#\{j:\sigma_j>\tau/2\}.
\]

This formula is specific to the unit-ball domain and Euclidean response norm. For a maximum-over-futures norm or another norm, use the induced norm; SVD is generally a comparison bound, not an exact formula.

### Nonlinear local lower bound

Let \(F\) map histories into a normed future-response space. Suppose a radius-\(\rho\) ball in a \((q+1)\)-dimensional subspace is contained in the certified domain, the derivative is \(L_F\)-Lipschitz, and its minimum gain on that subspace at \(h_0\) is at least \(\gamma_{q+1}\). Then every continuous \(q\)-coordinate summary has width at least

\[
L_q=\max\{0,2\rho\gamma_{q+1}-L_F\rho^2\}.
\]

This is a local topological obstruction, not a global nonlinear width formula.

### Finite-query lower bound

A finite collection of admissible futures can disprove a proposed dimension. For \(P\) sampled queries, let \(B_0\) be the sampled response-sensitivity matrix. Under common admissibility and a uniform derivative-variation bound, a conservative maximum-norm lower bound is

\[
L_q\ge
\max\left\{0,
\frac{2\rho\,\underline\sigma_{q+1}(B_0)}{\sqrt P}
-L_F\rho^2\right\}.
\]

A finite query set alone cannot certify global safety.

### Finite-net upper bound

If the future space is compact and response differences are uniformly \(2L\)-Lipschitz in the future variable, a \(\delta\)-net \(N_\delta\) gives

\[
d(h_1,h_2)\le
\max_{e\in N_\delta}|\Phi_e(h_1)-\Phi_e(h_2)|+2L\delta.
\]

Safety requires verified future coverage, regularity, and a bound over every summary fibre.

### Global projection and fibre-path bounds

For compact convex \(\mathcal Y\), fixed orthonormal \(Q\), and \(K_Q(y)=Q^\top(y-y_0)\), put \(P_Q=I-QQ^\top\). If

\[
\eta(Q)=\sup_{y,e}\|P_Q\nabla_y\Phi_e(y)\|_2,
\]

then

\[
W(K_Q)\le\operatorname{diam}(\mathcal Y)\eta(Q).
\]

More generally, for a \(C^1\) summary \(\psi\) whose fibres are path connected with uniform intrinsic path diameter \(D_\psi\), if discarded-direction sensitivity on \(\ker D\psi(y)\) is uniformly at most \(\eta\), then

\[
W(\psi)\le\eta D_\psi.
\]

Local tangent bounds do not control disconnected components of a fibre.

## 4. Transformation-compatible reuse

For \(T:\mathcal V_0\to\mathcal H_1\), distinguish:

1. **State sufficiency:** equal transformed states have the same target future signature.
2. **Summary descent:** a source summary factors continuously through \(T\) only when it is constant on transformation fibres; for continuity, use the quotient-map hypothesis.
3. **Response transfer:** target responses and admissibility are uniformly related to source futures.

If per-history response discrepancy is bounded by \(\eta_T\), target queries have a valid source pullback, admissibility matches, and the summary descends, source width \(\tau_0\) gives target width

\[
\tau_1\le\tau_0+2\eta_T.
\]

A continuous section \(s\) with \(T\circ s=\mathrm{id}\) gives another sufficient no-increase construction: \(K_1=K_0\circ s\). Under approximate metric transfer \(d_1(y_1,y_2)\le A d_0(sy_1,sy_2)+b\), tolerance transfers to \(A\tau+b\).

Neither section nor descent is necessary in every case. Failure of a sufficient condition is not itself proof of dimension increase.

Query expansion at fixed history space is monotone: the future metric and every fixed summary's fibre width can only increase or stay equal. Uncovered new futures require narrowing or a new certificate.

## 5. Important topology example

Let the source be \(X=[0,1]\), with future signature

\[
F_0(t)=(\cos2\pi t,\sin2\pi t).
\]

The source summary \(K_0(t)=t\) is one-dimensional and has zero width. The quotient transformation \(T(t)=F_0(t)\) maps to \(Y=S^1\), preserving every future response exactly and identifying the endpoints.

On \(S^1\), every continuous scalar summary has an antipodal equal-summary pair by Borsuk–Ulam, with future distance 2. Thus for tolerances below 2, the target requires two Euclidean coordinates. A quotient transformation can therefore increase minimum continuous safe-summary dimension even when future responses are exactly preserved.

A continuous section and summary descent are sufficient no-increase mechanisms, not necessary conditions.

## 6. Admissibility boundaries

A summary must factor the target admissibility signature:

\[
K(h_1)=K(h_2)\Rightarrow\mathcal A(h_1)=\mathcal A(h_2).
\]

If futures are admitted by continuous margins \(c(h,e)\le0\), retain signed margins rather than only Boolean regime flags. For an interval enclosure \(c\in[\underline c,\overline c]\):

- \(\overline c\le0\): admissibility certified.
- \(\underline c>0\): inadmissibility certified.
- Otherwise: ABSTAIN or narrow the validity/future domain.

A full-domain certificate preserves identical admissibility in each fibre. A narrowed certificate must explicitly identify the common future subset and excluded experiments. Empty common future sets do not count as a useful zero-width success.

## 7. Lifecycle budget

For a target summary fibre, cross-branch pairs must be checked; branchwise bounds alone are insufficient.

If target-summary compatibility gives source distance at most \(\tau_t+\delta_t\), and pairwise response transfer satisfies

\[
d_{t+1}(T_th_1,T_th_2)
\le A_t d_t(h_1,h_2)+b_t,
\]

then

\[
\tau_{t+1}\le A_t\tau_t+A_t\delta_t+b_t.
\]

Here \(b_t\) is pairwise physical/model transfer error and \(\delta_t\) is summary-partition change. Convert per-history error bounds to pairwise bounds consistently. Admissibility mismatch is never a numerical ledger term.

Across multiple stages, compose the recurrence along every certified lifecycle path and take the worst reachable branch. Verify cross-branch fibres and target admissibility.

## 8. Benchmark and proof obligations

### NAFEMS memory benchmark
Candidate upper path: shifted-play peak comparison, histogram bound, derivative cases, first-entry argument and credit stack. The peak comparison requires a common almost-everywhere variational-inequality set and an absolutely-continuous positive-part argument. Full event-pairing and first-entry replay remains to be independently checked. A matching lower bound for every continuous summary is still open. Do not claim minimality from the upper bound.

### Truss transformation benchmark
Freeze actual source/target models, validity domains, futures and QoIs. Verify the equilibrium branch and tangent margin. Compute the complete QoI derivative

\[
D_y\Phi_e=g_y-g_zG_z^{-1}G_y,
\]

including direct parameter dependence. Enclose future-observable gains and nonlinear variation. Construct a global summary and verify its fibres and admissibility. No model-specific validated truss certificate is established in this document.

### TA lifecycle composition
Define the transition graph, every inspection/repair/retrofit outcome, future admissibility, validity domain, state sufficiency, target summary, cross-branch fibres, and tolerance ledger. One unresolved branch blocks an unconditional lifecycle PASS.

## 9. Evidence and disposition policy

- CERTIFIED: every applicable obligation is verified for the declared scope.
- COUNTEREXAMPLE: a verified pair/future, admissibility mismatch, invalid state, or tangent direction violates a required condition.
- ABSTAIN: neither certificate nor genuine counterexample is established; identify the missing evidence.
- REUSE: original scope survives.
- TRANSFER: transformed state, branch and response budget are certified.
- NARROW: guarantee survives only on an explicitly restricted future or validity domain.
- INVALIDATE: a previously certified assumption or scope is contradicted.
- FAIL: a required property has a verified counterexample.

A topological dimension obstruction need not provide a concrete witness pair for a particular candidate summary. Do not fabricate one if recovery fails.

## 10. Current status and next work

**Derived on paper under stated assumptions:** future-metric formulation; exact behavioural quotient; linear Euclidean width theorem; conditional nonlinear topological lower bound; finite-net and global fibre upper bounds; transformation transfer; quotient-compatible width; continuous-section no-increase result; query-expansion monotonicity; signed-margin admissibility handling; lifecycle recurrence.

**Not established by this repository note:** Lean formalization, validated truss sensitivities/equilibrium, full NAFEMS event-ledger replay, NAFEMS matching lower bound, global nonlinear minimum-width characterization, or full TA lifecycle certificate.

Next order:
1. Formalize the linear width and transformation-transfer lemmas.
2. Complete NAFEMS event replay and seek an independent lower bound.
3. Acquire the actual truss source/target model and compute validated tangent/response enclosures.
4. Specify TA transition branches and cross-branch certificate rules.

No universal sharp characterization for nonlinear history-dependent structures is claimed. No novelty claim is made.


## 10. Permitted scope narrowing and exact toy benchmark

For a summary fibre \(H_z\), define the common future core \(C_K(z)=\bigcap_{h\in H_z}\mathcal A(h)\). A narrowed summary must retain every mandatory future in each core, bound response width over the core, and control per-history Hausdorff scope loss \(\kappa(K)=\sup_h d_H(\mathcal A(h),C_K(K(h)))\).

**Correction:** two histories in one fibre satisfy \(d_H(\mathcal A(h_1),\mathcal A(h_2))\le2\kappa(K)\), not \(\kappa(K)\). This is the Hausdorff triangle inequality through the common core. The antipodal dimension obstruction must use \(2\kappa\).

For the unit disk \(x^2+y^2\le1\), futures \(a,b\) at discrete distance one, mandatory future \(a\), admissibility \(\{a\}\) for \(x<0\) and \(\{a,b\}\) for \(x\ge0\), and mandatory response \(\Phi_a(x,y)=y\), the exact result is

\[
q_{\mathrm{narrow}}^*(\tau,\kappa)=
\begin{cases}
2,&\tau<2,\ \kappa<1,\\
1,&\tau<2,\ \kappa\ge1,\\
1,&\tau\ge2,\ \kappa<1,\\
0,&\tau\ge2,\ \kappa\ge1.
\end{cases}
\]

Upper summaries are \((x,y)\), \(y\), \(x\), and the constant map. The first-region lower bound follows from Borsuk–Ulam on the boundary circle. This is an exact mathematical toy result, not an engineering benchmark computation.

For finite futures with a discrete metric, Hausdorff scope loss is binary; weighted exclusion is a separate metric. An injective \(L\)-Lipschitz future correspondence with exact admissibility transfer commutes with common-core intersections and yields \(\kappa_{t+1}\le L\kappa_t\). Approximate admissibility correspondence alone requires a separately certified common target inner set.

**Status:** paper-level derivation only; no Lean proof or model-specific computation.

## 11. Sharper common-core lower bound

For two admissibility sets \(A_1,A_2\) with nonempty intersection, define

\[
s_{\cap}(A_1,A_2)=
\max\{d_H(A_1,A_1\cap A_2),d_H(A_2,A_1\cap A_2)\}.
\]

If two histories share a summary value, their fibre's common core \(C\) lies inside \(A_1\cap A_2\). Thus \(s_{\cap}(A_1,A_2)\le\kappa(K)\). This is sharper than the general pairwise bound \(d_H(A_1,A_2)\le2\kappa(K)\), and equals the Hausdorff difference for nested admissibility sets.

If every antipodal pair on an embedded \(S^q\) either has \(s_{\cap}>\kappa\) or mandatory-future response difference \(>\tau\), Borsuk–Ulam rules out every continuous \(q\)-coordinate narrowed summary. For weighted finite futures, replace \(s_{\cap}\) by the maximum weight of each side's set difference from the pairwise intersection.


## 12. Joint choice of summary and retained future set

The maximal common core \(C_K(z)=\cap_{h\in K^{-1}(z)}\mathcal A(h)\) minimizes scope loss for a fixed summary but can retain futures whose response variation is too large. The general narrowed representation chooses a compact set \(G(z)\) with

\[
\mathcal F_{\mathrm{must}}\subseteq G(z)\subseteq C_K(z).
\]

Its scope loss is the maximal \(d_H(\mathcal A(h),G(z))\); its response width is evaluated only over \(G(z)\). The maximum-core construction is a special case, not necessarily Pareto-optimal.

## 13. Approximate lifecycle transfer with selected retained futures

Let \(G_0(z)\) be a source retained set and \(G_1(z)=\Theta(G_0(z))\), with \(\Theta\) \(L\)-Lipschitz. Require target inner inclusion \(G_1(z)\subseteq\cap_h\mathcal A_1(Th)\), target outer coverage of every target-admissible future within \(\delta_A\) of \(\Theta(\mathcal A_0(h))\), summary-fibre compatibility (each target fibre preimage lies within a source fibre or has its own verified source width bound), and per-history response correspondence at most \(\eta_T\) on \(G_0\).

Then

\[
\kappa_1\le\delta_A+L\kappa_0,\qquad
\tau_1\le\tau_0+2\eta_T.
\]

The target inner set must be verified; approximate set proximity alone does not produce a common future. Injectivity of \(\Theta\) is unnecessary for these one-sided estimates. The theorem is conditional and not yet formalized or applied to a structural model.


## 14. Branch-complete lifecycle composition

For each target summary value \(w\), verify the complete source preimage \(P_w=\{h:K_{t+1}(T_th)=w\}\), including all incoming branches. Choose a source retained set \(G_t(w)\) common to \(P_w\), and bound source scope loss by \(\kappa_t+\delta_t^A\) and source response width by \(\tau_t+\delta_t^R\). Require target inner inclusion, outer admissibility coverage error \(\delta_t^{\mathrm{outer}}\), future-map Lipschitz constant \(L_t\), and pairwise response-transfer amplification/error \(A_t,b_t\).

Then

\[
\kappa_{t+1}\le L_t(\kappa_t+\delta_t^A)+\delta_t^{\mathrm{outer}},
\qquad
\tau_{t+1}\le A_t(\tau_t+\delta_t^R)+b_t.
\]

These bounds account for cross-branch fibre merges; branchwise estimates alone do not. Define \(c_t^A=L_t\delta_t^A+\delta_t^{\mathrm{outer}}\), \(c_t^R=A_t\delta_t^R+b_t\). The scope and response ledgers compose independently by the standard affine recurrence.

An unconditional lifecycle PASS additionally requires every target retained set to be common-admissible and mandatory-future-complete, positive physical tangent margin where required, and validity-domain inclusion. This theorem is conditional and not formally verified or applied to TA.


## 15. Finite cover-to-retained-future certificate

For a finite open cover \(U_i\) of compact history space, take a subordinate partition of unity \(\varphi_i\) and summary \(K(h)=(\varphi_i(h))\) into the nerve. For each realized simplex \(\sigma\), define the compact support region \(H_\sigma=\cap_{i\in\sigma}\operatorname{supp}\varphi_i\). Supply a compact retained set \(G_\sigma\) common-admissible and mandatory-future-complete on \(H_\sigma\), with scope loss at most \(\kappa\) and response width at most \(\tau\) there. Equal summary values have equal supports, proving safety.

A finite nerve of dimension \(d\) admits a PL embedding in \(\mathbb R^{2d+1}\). A checker needs an explicit rational vertex assignment and exact pairwise simplex-intersection checks; the generic existence bound alone is not a replayable witness.

For interval uncertainty \(Z\) in the summary value, compute all possible supports \(\Sigma(Z)\) and use \(G(Z)=\cap_{\sigma\in\Sigma(Z)}G_\sigma\). Recheck mandatory futures, common admissibility, scope and response over the union of possible support regions. If the robust intersection or bounds cannot be certified, ABSTAIN/NARROW. Do not select support using an arbitrary numerical threshold.


## 16. Feasible-cover upper theorem

Call a region \(U\) \((\tau,\kappa)\)-feasible when it has a compact retained future set \(G_U\) containing mandatory futures, contained in every \(\mathcal A(h)\) for \(h\in U\), with scope loss at most \(\kappa\) and response width over \(G_U\) at most \(\tau\) for every pair in \(U\).

A finite open cover by feasible regions with order at most \(d+1\) yields a partition-of-unity summary into its nerve. Equal summary values have identical positive-coordinate support; a deterministic cover element in that support supplies the retained future set. If the nerve embeds in \(\mathbb R^q\), composition gives a \(q\)-coordinate summary. Generic PL embedding gives \(q\le2d+1\). This is an upper bound only, not a minimality theorem.

For numerical support uncertainty, include every possible support and recheck the common retained set plus cross-support response/scope bounds; otherwise ABSTAIN/NARROW.


## 17. Margin-stratified cover construction

If admissibility changes at a non-clopen threshold, a globally admissibility-homogeneous open cover may not exist even though a safe summary does. Preserve admissibility with a continuous statistic \(g:\mathcal H\to\mathbb R^r\) satisfying equal-\(g\) implies equal admissibility. Combine it with partition-of-unity coordinates \(\varphi\) into a nerve. For each level \(s\) and realized support \(\sigma\), certify the compact region \(H_{s,\sigma}=\{h:g(h)=s,\ \varphi_i(h)=0\text{ outside }\sigma\}\) with a common retained future set, scope bound and response-width bound. If the nerve embeds in \(\mathbb R^d\), the joint summary has \(r+d\) coordinates and is safe.

The retained sets are now parameterized by \(s\); finite implementation requires uniform enclosures or a certified subdivision of the margin domain. This is a sufficient construction, not a minimum-dimension theorem.


## 18. General forbidden-pair topological lower bound

Let \(\mathcal B\) be a compact symmetric subset of the deleted product \((\mathcal H\times\mathcal H)\setminus\Delta\), consisting only of pairs violating either the common-core scope condition \(s_{\cap}\le\kappa\) or mandatory response bound \(d_M\le\tau\). A safe \(q\)-coordinate summary cannot merge any pair in \(\mathcal B\), so normalized differences \(f(h_1,h_2)=(K(h_1)-K(h_2))/\|K(h_1)-K(h_2)\|\) define an odd map \(\mathcal B\to S^{q-1}\).

Define the \(\mathbb Z_2\)-index as the least \(n\ge1\) admitting an equivariant map to \(S^{n-1}\), or infinity if none exists. Then \(q_{\mathrm{narrow}}^*\ge\operatorname{ind}_{\mathbb Z_2}(\mathcal B)\). The antipodal-sphere obstruction is a special case. Constructing a useful compact bad-pair set and computing its index remain open.

## 19. Limitation of feasible open covers

The feasible-open-cover theorem is a sufficient upper construction, not a characterization. In the disk model the identity summary is exactly safe, yet for \(\kappa<1\) no open neighbourhood crossing the admissibility threshold \(x=0\) is itself feasible. Thus the open-cover method can fail even when a safe summary exists. Preserve an admissibility margin \(g\) explicitly and use the margin-stratified construction; failure of the open-cover search is not an impossibility proof.


## 20. Minimal checker contract

Each stage carries three separate evidence groups: response-width budget \(\tau_t\), future-scope budget \(\kappa_t\), and physical correspondence evidence (tangent margin, residual/variation, branch and validity inclusion).

For every target summary value \(w\), verify its complete preimage \(P_w\) and a retained set \(G_t(w)\):

\[
G_t(w)\subseteq\bigcap_{h\in P_w}\mathcal A_t(h),
\qquad \mathcal F_{\mathrm{must}}\subseteq G_t(w),
\]

\[
\sup_{h\in P_w}d_H(\mathcal A_t(h),G_t(w))\le\kappa_t,
\]

\[
\sup_{h_1,h_2\in P_w}\sup_{e\in G_t(w)}
|\Phi_e(h_1)-\Phi_e(h_2)|\le\tau_t.
\]

Then verify transfer inner/outer admissibility, pairwise response constants and both lifecycle recurrences. Keep physical branch/margin evidence separate from numeric budgets. Store exact model/QoI/future/summary/verifier digests, complete fibre or cover-preimage representation, retained-set decoder, enclosures and branch graph.

Return CERTIFIED only when all applicable obligations pass. Verified separating pairs or domain mismatches are counterexamples; unresolved enclosures, fibres or coverage give ABSTAIN/NARROW. Solver success is not a substitute.


## 21. Finite-state memory: hypergraph coloring

For a finite discrete history set, continuous Euclidean dimension is not meaningful: any finite set can be injectively labelled by one real coordinate. Use minimum label count.

For each nonempty history subset \(S\), enumerate retained future masks \(G\) with \(\mathcal F_{\mathrm{must}}\subseteq G\subseteq\cap_{h\in S}\mathcal A(h)\). Mark \(S\) feasible if some \(G\) satisfies scope and response bounds. Feasibility is hereditary. The inclusion-minimal infeasible subsets form a forbidden hypergraph, and the minimum number of summary labels equals its chromatic number; fixed-length bits are \(\lceil\log_2 M^*\rceil\).

Pairwise checks are not complete: with mandatory \(m\), admissibility sets \(\{m,a,b\},\{m,a,c\},\{m,b,c\}\), distances \(d(m,a)=d(m,b)=d(m,c)=2\), and pairwise optional distances 1, every pair is feasible at scope 1 but the triple is infeasible. Exact enumeration is valid only for the declared finite state/future universe; continuous-domain claims need a separate coverage proof.


## 22. Scope metric is not intervention substitution

The finite checker reports a Hausdorff scope value and exact excluded-future identifiers separately. The Hausdorff value measures geometric coverage in the supplied future metric. It does **not** imply that an excluded experiment can be replaced by a nearby retained experiment, nor that the system may answer an excluded query. Such a query remains outside the retained certificate and must trigger NARROW/ABSTAIN unless a separate response-transfer theorem covers it.

If futures are categorical or non-substitutable, use a discrete metric or a separate weighted exclusion/capability-loss ledger. Mandatory futures remain hard inclusion constraints. The checker output lists the exact excluded futures per history so a small geometric scope score cannot hide operational capability loss.

The checker remains exact only for the declared finite future/history universe. Its metric is validated as a genuine finite metric; it does not infer the semantic suitability of that metric.


## 23. Exact finite memory–scope Pareto frontier

For a finite history block \(B\), enumerate all retained sets \(G\) with \(\mathcal F_{\mathrm{must}}\subseteq G\subseteq\cap_{h\in B}\mathcal A(h)\). Each has cost pair

\[
(\kappa_B(G),\tau_B(G))
=
\left(
\max_{h\in B}d_H(\mathcal A(h),G),
\max_{h_1,h_2\in B}\sup_{e\in G}|\Phi_e(h_1)-\Phi_e(h_2)|
\right).
\]

Discard dominated pairs to obtain the block Pareto set \(P(B)\). For a partition \(\Pi\) into at most \(M\) blocks and one retained set per block, aggregate costs by coordinatewise maximum. Let \(P_M\) be the nondominated aggregate pairs over all such partitions and retained sets. Then

\[
M^*(\tau,\kappa)=
\min\{M:\exists(\kappa',\tau')\in P_M,\ \kappa'\le\kappa,\ \tau'\le\tau\}.
\]

This is exact for the declared finite universe. With rational metric and response data, the Pareto points and all breakpoints are rational; \(M^*(\tau,\kappa)\) is piecewise constant on the finite threshold grid. The fixed-length label bit count is \(\lceil\log_2 M^*(\tau,\kappa)\rceil\).

The current checker solves one fixed \((\tau,\kappa)\) slice through hypergraph coloring. Full Pareto-frontier enumeration is a separate, more expensive extension and is not yet implemented.


## 24. Complexity of finite minimum-memory labels

Decision problem: given explicit finite histories/futures, rational metric and response data, thresholds \((\tau,\kappa)\), and integer \(M\), decide whether a safe narrowed summary with at most \(M\) labels exists.

The problem is in NP: a certificate is a partition into at most \(M\) blocks and one retained-future mask per block. An exact verifier checks common admissibility, mandatory inclusion, Hausdorff scope and response width in polynomial time using the explicit rational input.

It is NP-hard even with identical admissibility for every history, all futures mandatory, \(\kappa=0\), and fixed \(\tau=1/2\). Reduce graph colouring: for each vertex \(v\), create history \(h_v\); for each graph edge \(e=\{u,v\}\), create mandatory future \(q_e\), plus a constant-response dummy future. On \(q_e\), set responses to \(0\) at \(h_u\), \(1\) at \(h_v\), and \(1/2\) at every other history. Use a discrete future metric. A label block has response width at most \(1/2\) exactly when it contains no graph edge internally, i.e. exactly when it is an independent set. Therefore minimum safe labels equal graph chromatic number. This proves NP-completeness of the finite decision problem.

**Consequence:** exact finite minimum-memory search is exponential in the worst case unless P=NP. The checker has bounded exact-search limits and returns ABSTAIN on exhaustion. This is not a complexity claim about the continuous nonlinear summary problem.


## 25. Union-of-compatibility-graphs representation

For a fixed retained future set \(G\), define eligible histories

\[
V_G=\{h:G\subseteq\mathcal A(h),\ d_H(\mathcal A(h),G)\le\kappa\}.
\]

On \(V_G\), connect \(h,h'\) when \(D_G(h,h')=\sup_{e\in G}|\Phi_e(h)-\Phi_e(h')|>\tau\). Call the resulting incompatibility graph \(\Gamma_G\).

A finite block \(S\) is feasible exactly when there exists a retained set \(G\) for which \(S\subseteq V_G\) and \(S\) is independent in \(\Gamma_G\). Scope is a vertex eligibility condition; response width is pairwise compatibility for that fixed G.

If G is fixed (in particular, every future mandatory), the problem is ordinary graph colouring. If each label may select its own G, feasible blocks are the union of independent-set families over several graphs; that union need not be the independent-set family of one graph, and minimal forbidden hyperedges may have size greater than two.

This also suggests an implementation optimization: precompute eligible-history masks and incompatibility graphs per retained set, then test blocks against those structures. The current reference checker uses direct exact enumeration; this precomputation is not yet implemented.


## 26. Upper witness versus minimality proof

The output partition and retained set for each label block form a polynomial-size feasibility witness that \(M\) labels suffice. They can be checked independently by verifying common admissibility, mandatory futures, scope loss and response width.

Claiming that \(M\) is *minimum* additionally requires proving that no \((M-1)\)-label partition exists. The finite decision problem is NP-complete, so that lower-bound task is not expected to have a generic polynomial-size certificate verifiable in polynomial time unless NP = coNP.

The current reference implementation exhaustively searches the smaller label counts and returns the minimum when the search completes within its limits. It reports search counts, but does **not** emit a standalone non-colourability proof tree or SAT/DRAT proof object. Thus:
- the returned blocks independently witness the upper bound \(M^*\le M\);
- the minimum claim relies on trusting/replaying the exact exhaustive implementation for the lower bound;
- an independently replayable proof tree (or an unsatisfiability proof for an exact SAT encoding) remains an open implementation obligation;
- proof/search limit exhaustion must return ABSTAIN, not a minimum claim.

This is a finite-algorithm trust boundary, not a continuous-mechanics theorem.


## 27. Continuous summaries versus finite labels

If \(\mathcal H\) is connected and the finite label set \(\{1,\ldots,M\}\) has the discrete topology, every continuous map \(K:\mathcal H\to\{1,\ldots,M\}\) is constant: the continuous image of a connected space is connected, while a finite discrete space has only singleton connected subsets.

Therefore the finite hypergraph checker solves the exact label problem on the declared finite/discrete history universe only. It does not establish bit complexity for a connected continuous mechanics domain. Nontrivial finite coding of such a domain requires a quantization/piecewise representation with explicit cell coverage, boundary treatment and quantization-error bounds, or a continuous real-valued summary followed by a separately analyzed encoder.


## 28. Quantizing a continuous summary into finite bits

Finite labels on a connected continuous history domain are discontinuous, but a two-stage representation is possible: first compute a continuous summary \(K:\mathcal H\to\mathbb R^q\), then apply a finite quantizer \(Q\).

Assume admissibility factors through \(K\), with finitely many admissibility signatures \(A_1,\ldots,A_R\), and assume

\[
d(h_1,h_2)\le\tau_0+L\|K(h_1)-K(h_2)\|_2
\]

whenever admissibility matches. For each admissibility stratum \(\mathcal H_r\), cover \(K(\mathcal H_r)\) by \(N_r\) balls of radius \(\delta/2\). Label a history by its stratum and a deterministic covering-ball assignment. Equal labels then imply identical admissibility and \(\|K(h_1)-K(h_2)\|_2\le\delta\). Thus

\[
W_Q\le\tau_0+L\delta,
\qquad
M\le\sum_{r=1}^R N_r,
\qquad
b\le\left\lceil\log_2\sum_r N_r\right\rceil.
\]

The quantizer is not continuous; the underlying summary \(K\) remains continuous. This theorem bridges continuous summary dimension to finite bit storage without contradicting the connected-domain obstruction. Infinite admissibility signatures or unresolved threshold cells require additional structure or narrowing.


## 29. Packing lower bound and covering upper bound for finite bits

Define \(P_\tau(\mathcal H,d)\) as the maximum cardinality of a set of histories pairwise separated by extended future distance strictly greater than \(\tau\). Any finite-label safe summary must assign distinct labels to every member of such a set, so

\[
M^*(\tau)\ge P_\tau(\mathcal H,d),
\qquad
b^*(\tau)\ge\lceil\log_2P_\tau(\mathcal H,d)\rceil.
\]

Under the continuous-summary quantization assumptions, if \(\tau>\tau_0\), \(L>0\), and there are finitely many admissibility strata, then

\[
P_\tau(\mathcal H,d)
\le M^*(\tau)
\le
\sum_r N\!\left(K(\mathcal H_r),\frac{\tau-\tau_0}{2L}\right),
\]

where \(N(X,\epsilon)\) is the covering number by radius-\(\epsilon\) balls. The upper bound is for the specified summary \(K\); the packing lower bound applies to every finite-label summary.

For finite archives, pairwise packing may be weaker than exact hypergraph colouring because higher-order infeasible blocks need not contain an infeasible pair. Packing is a broad lower bound; the finite hypergraph is the exact finite label characterization.


## 30. Packing–covering bracket for finite-bit memory

With finitely many admissibility strata \(\mathcal H_r\), each equipped with its finite future-response metric, let \(P_r(\tau)\) be the maximum size of a pairwise \(>\tau\)-separated set and \(N_r(\epsilon)\) the radius-\(\epsilon\) covering number. Then the minimum full-domain safe label count obeys

\[
\sum_r P_r(\tau)\le M^*(\tau)\le\sum_r N_r(\tau/2).
\]

The lower bound uses one distinct label per separated history and per admissibility stratum. The upper bound uses a radius-\(\tau/2\) cover in each stratum and a deterministic assignment to covering balls.

If each stratum is Ahlfors/metric-regular of dimension \(d_r\), with packing and covering numbers comparable to \(\epsilon^{-d_r}\), then for finitely many strata

\[
\log_2 M^*(\tau)=d_{\max}\log_2(1/\tau)+O(1),
\quad d_{\max}=\max_r d_r.
\]

This gives a finite-bit entropy law. It does not identify primitive-profile entropy with future-response cache entropy unless the two metrics are proved equivalent or comparable on the declared domain.


## 32. Precomputed retained compatibility graphs

The finite checker now precomputes one compatibility graph per candidate retained set. Eligible vertices are histories for which the retained set is admissible and its scope loss is within budget. Incompatibility edges join pairs whose response distance over that retained set exceeds tau. A history block is feasible exactly when it is contained in the eligible vertex set and independent in at least one retained-set graph.

This implements the union-of-graphs characterization and avoids recomputing scope and pairwise response tests for every history block. A separate compatibility-check work limit returns ABSTAIN. Retained sets are visited in descending size and deterministic order, preserving the prior largest-retained-set tie-break.

Regression evidence: the test suite now compares the precomputed graph result against direct retained-set enumeration for every nonempty subset of the three-history example. It also tests ABSTAIN on compatibility-check exhaustion. Local replay: 13/13 tests pass. The sample precomputes six nonempty graphs, checks eight retained candidates and three history pairs, and returns the same exact two-label/one-bit result. This is a small correctness regression, not a general performance benchmark; worst-case complexity remains exponential.


## 33. Scope-factor correction: the common-core inclusion gives a kappa bound

An earlier addendum stated the generic pairwise bound \(d_H(A_1,A_2)\le2\kappa\), by the triangle inequality through the retained set. That is valid but not sharp under the actual definition, because the retained set is required to be a subset of both admissibility sets.

If \(G\subseteq A_1\cap A_2\) and \(d_H(A_i,G)\le\kappa\), then \(G\subseteq A_1\cap A_2\subseteq A_i\). By monotonicity of distance to nested sets,

\[
d_H(A_i,A_1\cap A_2)\le d_H(A_i,G)\le\kappa.
\]

Hence

\[
\boxed{
s_{\cap}(A_1,A_2)\le\kappa,
\qquad
d_H(A_1,A_2)\le s_{\cap}(A_1,A_2)\le\kappa.
}
\]

The earlier \(2\kappa\) statement remains a valid but weaker consequence and is superseded as the sharp pairwise bound. The common-core Borsuk–Ulam obstruction already used \(s_{\cap}\le\kappa\), so its threshold and the exact disk benchmark are unchanged.


## 34. Fixed mandatory-core graph fast path

If the mandatory future set \(M=\mathcal F_{\mathrm{must}}\) itself has scope loss at most \(\kappa\) for every singleton history,

\[
\max_{h\in\mathcal H}d_H(\mathcal A(h),M)\le\kappa,
\]

then it is a universal feasible retained core. Every other permitted retained set \(G\) contains \(M\), so response width over \(M\) is no greater than response width over \(G\). Thus a block is feasible for some retained set if and only if it is response-feasible over the fixed mandatory core. The entire label problem reduces exactly to one incompatibility graph on \(\mathcal H\).

The implementation now detects this condition and precomputes only the mandatory-core graph for minimum-label search. For each final label block, it separately searches for the largest feasible retained set so the output preserves optional futures when possible. A compatibility-check limit and final retained-set limit still return ABSTAIN.

Local replay: 15/15 tests pass. Regression covers equivalence with direct retained-set enumeration in mandatory-core mode and verifies that the final per-block output restores a larger optional retained set when available. This is an exact fast path, not a worst-case complexity improvement for instances where the mandatory core fails the scope bound.


## 35. Exact greedy coloring for one mandatory future

In fixed mandatory-core mode, suppose the mandatory set contains exactly one future \(e_0\). Every history is a scalar point \(x_h=\Phi_{e_0}(h)\). A label block is feasible exactly when its scalar response range is at most \(\tau\).

Sort histories by \(x_h\), breaking ties by ID. Repeatedly take the smallest unassigned value \(a\) and place every remaining history with \(x_h\le a+\tau\) into the next label. This greedy interval partition is optimal: any feasible block containing the smallest remaining point is contained in \([a,a+\tau]\), so replacing it by the greedy block cannot increase the number of subsequent blocks.

The checker now uses this \(O(n\log n)\) coloring path when the mandatory-core condition holds and there is exactly one mandatory future. It still performs a final retained-set selection per label block to preserve optional futures when possible. The minimal forbidden hyperedges are exactly the incompatible response pairs.

Local regression: 12 seeded scalar instances agree with exhaustive hypergraph coloring, and an optional-future case verifies that the final block retains the optional future when safe. Worst-case complexity for multiple mandatory futures or a non-universal mandatory core remains unchanged.

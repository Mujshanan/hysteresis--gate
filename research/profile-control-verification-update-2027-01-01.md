# ProfileControl verification update — 2027-01-01

## Scope

This note records the locally replayed ProfileControl evidence available on 1 January 2027. It is a verification/status note, not a claim that the Lean development is complete or that one canonical repository bundle now reproduces every result.

The certificate archive used for the exact stage replays came from the user's Library artifact \`profile_x5f_control_x5f_code.zip\` (SHA-256:
\`c18f74ec98d319e6e2d1445d186aedeacf476951b9a72203de882ed9be59ee6f\`). It is not the same file as the smaller certificate ZIP currently stored at the root of this repository. The Library archive contained \`cert_I1.json\`, \`cert_I2.json\`, \`cert_II.json\`, \`cert_III.json\`, the replay/build scripts, \`verify_analytic.py\`, and \`ProfileControl.lean\`.

## New low-load value formula

Let \(\mathcal C(\Gamma)\) denote the optimal value for the stated ProfileControl problem. The low-load interval is now covered by a valid upper-bound argument and a matching explicit feasible control:

\[
\mathcal C(\Gamma)=
\begin{cases}
3\Gamma,&0\leq\Gamma\leq \tfrac18,\\[2mm]
\Gamma+\sqrt{2\Gamma}-\tfrac14,
&\tfrac18\leq\Gamma\leq\Gamma_0.
\end{cases}
\]

Here
\[
\Gamma_0\in
[0.164116594820923,\;0.164116594822168].
\]

The endpoint is selected by the unique root \(b_0\in(0,1)\) of
\[
P(b)=4b^4-8b^3-11b^2-3b+9,
\]
isolated by the rational interval
\[
b_0\in[0.688829199973,\;0.688829199974].
\]
The associated endpoint enclosures include
\[
A_0\in[0.238254410276678,\;0.238254410278140],
\quad
N_0\in[0.811170800026,\;0.811170800027],
\]
\[
a_0\in[0.0729163897478601,\;0.0729163897503222],
\quad
\mathcal C(\Gamma_0)\in
[0.487032984569511,\;0.487032984571762].
\]

### Upper bound

Use the exact objective identity
\[
J=G(1)-G(2)+G(4)
\]
and define
\[
\delta_1=\Gamma-G(1),\quad
\eta_2=\Gamma+G(2),\quad
\delta_4=\Gamma-G(4).
\]
Then
\[
3\Gamma-J=\delta_1+\eta_2+\delta_4.
\]
For \(v_1=G'(1)\) and \(v_2=G'(2)\), the control and fuel constraints give \(|v_i|\leq1\), while the contact estimates give
\[
\delta_1\geq v_1^2/2,\qquad
\eta_2\geq v_2^2/2.
\]
The corrected middle-interval extremal inequality is
\[
G(1)-G(2)
\leq-\frac{v_1+v_2}{2}
+\frac{1-(v_2-v_1)^2}{4}.
\]
With \(x=(v_1+v_2)/2\), \(y=(v_2-v_1)/2\), and \(q=\sqrt{2\Gamma}\), these imply, for \(\Gamma\geq1/8\),
\[
3\Gamma-J\geq
\max\{x^2+y^2,\;2\Gamma+x-\tfrac14+y^2\}
\geq(q-\tfrac12)^2.
\]
Consequently
\[
J\leq\Gamma+\sqrt{2\Gamma}-\tfrac14.
\]

### Matching feasible control

Set \(a=q-\tfrac12\) and
\[
X=\frac{1-a-\sqrt{\tfrac12-4a-a^2}}2,\qquad
Y=\frac{2-a-\sqrt{3-8a-3a^2}}2,
\]
with \(T_1=1-a\), \(T_2=2-a\). The control is \(+1\) on \([0,X]\), \(-1\) on \([T_1-X,3/2]\), \(+1\) on \([3/2,2+a+Y]\), and \(-1\) on \([4-Y,4]\), and zero elsewhere. The exact checks establish zero mean, \(\|u\|_\infty\leq1\), \(\|u\|_1=2M\leq2\), the state bound, the required endpoint conditions, and
\[
J=3\Gamma-a^2
=\Gamma+\sqrt{2\Gamma}-\tfrac14.
\]
At \(a=a_0\), the control meets the existing Regime-I endpoint data. This is a replacement proof on the stated interval; it does not revive the earlier invalid global argument.

## Exact certificate and analytic verification

The four archived Krawczyk stages were replayed individually using exact arithmetic:

| Stage | Exact records replayed | Result |
|---|---:|---|
| I1 | 210 / 210 | PASS |
| I2 | 210 / 210 | PASS |
| II | 171 / 171 | PASS |
| III | 22 / 22 | PASS |
| **Total** | **613 / 613** | **PASS** |

The single all-stage \`replay_certificates.py\` orchestration timed out. The timeout is not treated as a failed certificate: each stage's exact \`replay_record\` was run separately and every record passed. A separate structural audit also passed:
- stored system metadata expressions agree exactly with \`certify_reduced.build_systems()\`;
- the exact \(\alpha\)-coverage is \([0,1483/10000]\), with no gaps;
- the \(ap=0\), \(A=0\), and \(am=0\) transition boxes are contained in the adjacent branch uniqueness boxes;
- the Regime-IV endpoint \(\mu_*\) lies in the Regime-III \(am=0\) uniqueness box.

The archived \`verify_analytic.py\` passed its Regime-IV–VI assertions, including switch values, control lengths, state/objective identities, slope identities, endpoint matching, ordering, sign checks, and the Regime-III/IV algebra. The separate symbolic check of the Regime-IV envelope relation also passed:
\[
\frac{d\mathcal C_{\rm IV}}{d\mu}
-\mu\frac{d\Gamma_{\rm IV}}{d\mu}=0,
\qquad
\frac{d\mathcal C_{\rm IV}}{d\Gamma_{\rm IV}}=\mu.
\]

These are exact stage and analytic checks over their declared certificate domains. They are not, by themselves, a proof that every regime has been assembled into one global primal-dual certificate.

## Concavity: precise conclusion

The value function is globally **weakly concave**. If \(u_1,u_2\) are feasible at \(\Gamma_1,\Gamma_2\), then
\(u_\theta=\theta u_1+(1-\theta)u_2\) is feasible at
\(\Gamma_\theta=\theta\Gamma_1+(1-\theta)\Gamma_2\): the box, \(L^1\), mean-zero, endpoint, and state constraints are convex, and the state depends linearly on \(u\). Since \(J\) is linear, taking suprema gives
\[
\mathcal C(\Gamma_\theta)\geq
\theta\mathcal C(\Gamma_1)+(1-\theta)\mathcal C(\Gamma_2).
\]
This establishes weak concavity directly, without relying on branch derivatives or a stitched supergradient certificate.

Do **not** claim strict concavity on the full domain: the verified branch
\(\mathcal C(\Gamma)=3\Gamma\) on \([0,1/8]\) is affine on a nontrivial interval. Strict slope decrease on selected higher-regime portions does not change that fact, and the complete strict-slope audit across all intermediate cells is not claimed here.

## Current status

| Claim | Status | Exact scope / limitation |
|---|---|---|
| Low-load value formula | **PROVED** | \(0\leq\Gamma\leq\Gamma_0\), with the two pieces stated above. |
| Corrected deficit upper bound | **PROVED** | \(\Gamma\geq1/8\) on the stated problem; matching primal attainment checked through \(\Gamma_0\). |
| Archived Krawczyk records | **PASS** | 613 / 613 exact records, replayed stage-by-stage from the Library archive. |
| Regime-IV–VI analytic assertions | **PASS** | The assertions and endpoint/slope identities present in the archived verifier. |
| Global weak concavity | **PROVED** | Follows from convexity of the feasible family and linearity of the objective. |
| Global closed-form value profile / stitched primal-dual certificate | **MISSING** | The evidence above is not one unified certificate covering every budget and every regime. |
| Strict concavity on the entire domain | **FALSE** | The low-load segment \([0,1/8]\) is affine. |
| Lean compilation | **UNVERIFIED** | No \`lean\` or \`lake\` executable was available in the replay environment. |
| Lean integration-by-parts identity | **MISSING** | \`Certificate.identity\` remains an explicit field/hypothesis in \`ProfileControl.lean\`; it has not been discharged there. |

The local scan found no actual \`sorry\` or \`admit\` proof term in the archived Lean file, but source inspection is not a compilation result.

## Remaining work

1. Prove \`Certificate.identity\` in Lean from the integral/regularity assumptions, rather than leaving it as certificate data.
2. Run the project with its pinned Lean/Mathlib toolchain and compile the intended target; record the exact command, commit, and logs.
3. Put the verifier scripts, certificate payloads or a fetchable immutable archive, dependency versions, and replay command into one canonical repository release. The Library archive used here is not yet mirrored by this note.
4. If a strict-concavity theorem on a restricted higher-load interval is still desired, certify the required supergradient/slope monotonicity on every cell and transition in that interval. Do not state it for the full domain.

## Reproducibility fingerprints

The three standalone low/intermediate/high-regime verifier scripts used in this review have these SHA-256 digests:

- \`verify_profilecontrol_low_regime.py\`: \`274ffa6422a4daf781604fdb8e07ce3f2cd7d2de2abde1203b41c61a034e1a60\`
- \`verify_profilecontrol_intermediate_branch.py\`: \`f6565c01e968b861afe5c0b381c41cbcd3a39979068c3048ca803033ad7ca80a\`
- \`verify_profilecontrol_high_regimes.py\`: \`d502aa36346acb4091c6f65c48051012b0b3bfbbf3047316cbab285b1e3cf756\`

The stage certificate and analytic-verifier file digests are preserved in the archive's \`SHA256SUMS.txt\`. The three standalone verifier scripts and a stage-bounded replay driver are now committed under `verification/profilecontrol/` on the review branch, with a README and SHA-256 manifest. The larger source/certificate archive itself remains in the user's Library and is not yet mirrored into GitHub; it is distinct from the smaller root-level certificate ZIP.

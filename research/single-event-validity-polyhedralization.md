# Single-event yielding validity as polyhedral constraints

**Status:** exact algebraic reduction under a fixed affine elastic predictor and fixed stiffness/environment; not yet connected to the physical USFO/Hysteresis Gate constitutive generator.

## 1. Elastic predictor and first hit

Fix one load segment
\[
f(t)=f_q+t\,\Delta f,\qquad 0\le t\le1,
\]
and freeze the active slip state before the first yield event. Write the trial stress as
\[
s_j(t,p)=a_j(f(t))-Q_{jA}p_A-Q_{jI}p_I+G_j\eta_I
         =s_j^0(p)+t v_j,
\]
where $s_j^0(p)$ is affine in the segment-start state and $v_j=a_j(\Delta f)$ is constant on this fixed load segment.

For a proposed first event $(i,\sigma)$, with $\sigma\in\{-1,+1\}$, require
\[
d_i:=\sigma v_i>0.
\]
The signed hitting time is
\[
t_i(p)=\frac{r_i-\sigma s_i^0(p)}{d_i}.
\]
The event occurs within the segment exactly when
\[
0\le r_i-\sigma s_i^0(p)\le d_i.
\]
These are affine inequalities in $p$.

Start admissibility is separately
\[
-r_j\le s_j^0(p)\le r_j\quad(j\in A).
\]
For every non-yielding candidate $j\ne i$, require its stress to remain admissible through the first event. Since $s_j(t,p)$ is affine in $t$, checking $t=0$ and $t=t_i$ suffices. The endpoint inequalities at $t_i$ can be written without division:
\[
\tau\left[d_i s_j^0(p)+v_j(r_i-\sigma s_i^0(p))\right]
\le r_jd_i,
\qquad \tau\in\{-1,+1\}.
\]
Every expression is affine in $p$ because $d_i$ and $v_j$ are fixed constants. Thus the closed first-hit validity region is polyhedral.

If a *unique* first event is required, replace weak nonyielding endpoint bounds by a positive event-separation slack $\epsilon_{\rm evt}>0$:
\[
\tau s_j(t_i,p)\le r_j-\epsilon_{\rm evt}.
\]
This avoids pretending that a closed polyhedron distinguishes a strict event ordering. If simultaneous events are permitted, retain weak inequalities and record the equality stratum explicitly.

## 2. Yielding subsegment and next event

After event $i$, let the active yielding set be $Y$ with signs $\sigma_Y$. Keep $N=A\setminus Y$ fixed until the next event. The consistency equations give
\[
p_Y(t)=Q_{YY}^{-1}\left[a_Y(f(t))-\sigma_Y\odot r_Y
-Q_{YN}p_N-Q_{YI}p_I+G_Y\eta_I\right].
\]
For linear loading and fixed $Q$, this is affine in $t$:
\[
p_Y(t)=p_Y(t_i)+(t-t_i)u_Y,
\qquad u_Y=Q_{YY}^{-1}a_Y(\Delta f).
\]
The prescribed slip direction is certified by
\[
\sigma_Y\odot u_Y\ge0.
\]
This condition is state-independent on the fixed cell. If it fails, the proposed active sign pattern is invalid on that load subsegment.

For a non-yielding index $j\in N$, the stress evolves with constant rate
\[
w_j=v_j-Q_{jY}u_Y,
\qquad
s_j(t)=s_j(t_i)+(t-t_i)w_j.
\]
A proposed next event $(j,\tau)$ requires $\tau w_j>0$ and has time
\[
t_j=t_i+\frac{r_j-\tau s_j(t_i)}{\tau w_j}.
\]
Once the signs of the fixed denominators are certified, $t_j$ is affine in the original segment-start state: $t_i$ is affine, $s_j(t_i)$ is affine, and $w_j$ is constant. The conditions $t_i\le t_j\le1$ and the endpoint admissibility of all remaining non-yielding stresses are therefore affine inequalities. As above, strict event ordering requires a positive separation slack; equality describes a simultaneous-event stratum.

After the event, enlarge $Y$, append the new sign, recompute $Q_{YY}^{-1}$ and all rates, and repeat. This constructs a finite event tree of affine subsegment maps and polyhedral validity cells, provided every denominator is bounded away from zero and the number of events is finite.

## 3. What this establishes

Under fixed $Q$, affine loading, fixed environment variables (or environment variables included in the state), and certified nonzero event-rate denominators:

- each proposed first-hit time is affine in the segment-start state;
- first-hit-before-end and nonyielding-before-hit conditions are polyhedral;
- each fixed active-set consistency path is affine in the segment parameter;
- each next-event time is affine in the segment-start state;
- event-order cells can be intersected with phase polyhedra before the phase-inclusion and margin LPs are solved.

The proof is direct substitution and multiplication by denominators whose signs have already been fixed. No bilinear constraints remain on such a sign cell.

## 4. What remains outside this reduction

1. If $Q$ or $a(\Delta f)$ varies with parameters, certify denominator signs and coefficient enclosures over parameter cells; otherwise subdivide.
2. If $Q_{YY}$ is singular or poorly conditioned, the consistency map may not exist or may be numerically unstable. Prove invertibility and enclose its inverse before using the formulas.
3. If load paths are nonlinear or piecewise affine, split at every load breakpoint and repeat the construction.
4. If the active set can unload/reverse, add the corresponding sign-change and complementarity event surfaces; the monotone-yielding formula above is insufficient.
5. Event-separation slack is a genuine hypothesis for unique ordering. Setting it to zero admits ties and requires explicit simultaneous-event handling.
6. This reduction derives candidate validity inequalities; it does not prove the actual physical model obeys the assumed stress law, nor does it certify any concrete network until its coefficients and inequalities are instantiated and checked.

**Disposition:** first-hit/event-order polyhedralization is now algebraically explicit for fixed-coefficient affine loading. Physical realization and exact rational/interval replay remain open; overall cycle certification stays **ABSTAIN**.

# Regime VII saturation certificate

## Problem

Maximize
\[
J=G(1)-G(2)+G(4)=\int_0^4 K(s)u(s)\,ds
\]
subject to
\[
G''=u,\quad G(0)=G'(0)=0,\quad G'(4)=0,
\]
\[
|u|\le 1,\qquad \int_0^4 |u|\,ds\le2,\qquad
\int_0^4u(s)\,ds=0,\qquad |G(t)|\le\Gamma.
\]
Here
\[
K(s)=(1-s)_+-(2-s)_++(4-s)_+
=\begin{cases}
3-s,&0\le s\le1,\\
2,&1\le s\le2,\\
4-s,&2\le s\le4.
\end{cases}
\]

## Dual certificate for the upper bound

Use the equality multiplier \(\lambda=3/2\), fuel multiplier
\(\tau=1/2\), and zero state multiplier. Since \(\int u=0\),
\[
J=\int_0^4 \phi(s)u(s)\,ds,\qquad
\phi(s)=K(s)-\frac32.
\]
For every real \(a\ge0\), \(0\le v\le1\), and \(\tau\ge0\),
\[
av\le(a-\tau)_++\tau v.
\]
Applying this with \(a=|\phi(s)|\), \(v=|u(s)|\), and \(\tau=1/2\),
\[
\phi(s)u(s)
\le \left(|\phi(s)|-\frac12\right)_+
+\frac12|u(s)|.
\]
The excess integral is exactly
\[
\begin{aligned}
\int_0^4\left(|K(s)-\tfrac32|-\tfrac12\right)_+ds
&=\int_0^1(1-s)\,ds+\int_3^4(s-3)\,ds\\
&=\frac12+\frac12=1.
\end{aligned}
\]
(The integrand vanishes on \([1,3]\).) Therefore every feasible control satisfies
\[
J\le1+\frac12\int_0^4|u(s)|\,ds\le2.
\]
This is a valid dual upper-bound certificate. It does not use the state-obstacle constraint, so it applies for every \(\Gamma\).

## Matching primal witness for \(\Gamma\ge3\)

Take
\[
u_*(s)=
\begin{cases}
1,&0\le s\le1,\\
0,&1<s<3,\\
-1,&3\le s\le4.
\end{cases}
\]
Then \(|u_*|\le1\), \(\int_0^4u_*=0\), and
\(\int_0^4|u_*|=2\). Its state is
\[
G_*(t)=
\begin{cases}
t^2/2,&0\le t\le1,\\
t-1/2,&1\le t\le3,\\
5/2+(t-3)-(t-3)^2/2,&3\le t\le4.
\end{cases}
\]
Thus \(G_*(0)=G_*'(0)=G_*'(4)=0\), and
\[
0\le G_*(t)\le G_*(4)=3.
\]
It is feasible whenever \(\Gamma\ge3\). Moreover,
\[
J(u_*)=G_*(1)-G_*(2)+G_*(4)
=\frac12-\frac32+3=2.
\]
The primal value equals the dual upper bound. Consequently
\[
\boxed{C(\Gamma)=2\quad\text{for every }\Gamma\ge3.}
\]

## Complementary-slackness check

On the support of \(u_*\), \(|\phi|\ge1/2\) and
\(\phi u_*=|\phi||u_*|\). Where \(|\phi|<1/2\), \(u_*=0\).
The fuel constraint is active. Hence equality holds pointwise in the
support inequality and globally in the dual bound.

## Scope

This closes the saturation regime (VII), conditional only on the stated
primal problem. It does not supply the missing primal controls, state
profiles, or dual measures for Regimes IV–VI, nor does it prove their
transition matching.

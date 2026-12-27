# Primitive-metric cluster encoding: proof audit and decoder status

Date: 2026-12-27

## Result

The provisional pair-compensation lemma can be replaced by a simpler cumulative-sign construction. It uses three monotone cumulative coordinates for lengths of the (+1), (-1), and (0) slope pieces. This avoids pairing difficulties for unequal segments, clusters shorter than the quantization scale, and unpaired block endpoints.

The construction establishes the no-(sqrt{log}) primitive covering upper bound for the declared finite-piecewise-affine scalar-play profile class, subject to the shell/endpoint conventions below. It does **not** produce a reachable representative.

## Finite-shell code

Fix a shell ([a,2a]), with
[
a_*=sqrt V,arepsilon^{1/4},qquad
W=a^2/V,qquad eta=arepsilon/W.
]
For (age a_*), (Wgesqrtarepsilon) and (W/eta=W^2/arepsilon).

Partition the shell into blocks of length at most (W). On a block (I=[b,b+L]), split the profile into maximal affine pieces with slopes (sigma_rin{-1,0,+1}), lengths (ell_rle W). Let (P,N,Z) be cumulative lengths of the positive-, negative-, and zero-slope pieces. At every segment endpoint quantize each cumulative coordinate downward to the (eta)-grid:
[
widehat P=etalfloor P/etafloor,quad
widehat N=etalfloor N/etafloor,quad
widehat Z=etalfloor Z/etafloor.
]
Each decoded segment length is the increment of its corresponding quantized cumulative coordinate. It is nonnegative, and its alphabet has (O(1+W/eta)) symbols. The cumulative errors remain in ([0,eta)). Thus corresponding endpoint horizontal coordinates differ by at most (3eta), and profile ordinates differ by at most (2eta), apart from the block-start value.

Concatenate decoded segment lengths in the same slope order. Total decoded block length differs from (L) by at most (3eta). For (Lge6eta), linearly rescale the decoded horizontal coordinate to the original block. The monotone piecewise-linear correspondence between original and decoded segment endpoints has displacement (O(eta)); corresponding vertical values differ by (O(eta)). Since the original profile is 1-Lipschitz, the ambient decoded block profile satisfies
[
|alpha-widehatalpha|_{L^infty(I)}le C_alphaeta
]
for an absolute constant (a conservative constant such as 10 suffices). If (L<6eta), use a constant block center; its profile error is at most (6eta). The third cumulative coordinate handles a zero-slope tail without a special pairing rule.

At each block boundary, the decoded endpoint profile value is within (O(eta)) of the true value. Encode a correction from a fixed finite alphabet so the next block-start error is reset to at most (eta/2). Encode the first shell profile value once, at (O(log(2+a/eta))) bits.

The number of segment chunks across all blocks is at most (k_a+O(a/W)), where (k_a) is the shell breakpoint count. Each chunk costs (O(log(2+W/eta))) bits.

## Primitive table correction

For block (I_j), define
[
E_j=int_{I_j}(alpha-widehatalpha),dh.
]
Then
[
|E_j|le C_alpha Weta=C_alphaarepsilon.
]
Quantize the cumulative residual (S_j=sum_{i<j}E_i) to the (arepsilon)-grid and encode successive differences. Since each (E_j=O(arepsilon)), these differences have a fixed finite alphabet.

Within each block, define the primitive-table center by integrating (widehatalpha) and adding a linear ramp with endpoint increment equal to the decoded residual difference. The cumulative primitive error at block boundaries is at most (arepsilon/2); inside a block it is (O(arepsilon)). Encode the absolute primitive value at the shell's left endpoint once, at (O(log(2+a^2/arepsilon))) bits.

This is an **ambient primitive-table code**. The center need not be the primitive of a reachable play profile.

## Shell count

Using (k_ale V/a) and (a/W=V/a), the shell cost is
[
B_ale Crac Valeft[1+logleft(2+rac{W^2}{arepsilon}ight)ight]
+Clograc{2+a^2}{arepsilon}.
]
For dyadic shells (a=2^j a_*),
[
rac{W^2}{arepsilon}=2^{4j},
]
and hence
[
B_ale Csqrt V,arepsilon^{-1/4}2^{-j}(1+j)
+Clograc{2+a^2}{arepsilon}.
]
The leading geometric sum is (O(sqrt V,arepsilon^{-1/4})). The shell-anchor overhead is (O(log^2((2+V)/arepsilon))). The small-shell second-difference grid contributes the same leading order plus logarithmic overhead.

Therefore, for the declared finite-piecewise-affine scalar-play class with breakpoint budget (sum h_ile V), virgin state, and common zero tail (H_{max}le V),
[
oxed{
log N_P(arepsilon)le
Cleft[
sqrt V,arepsilon^{-1/4}
+log^2rac{2+V}{arepsilon}
ight].
}
]
For fixed (V>0) as (arepsilondownarrow0), the existing reachable bump packing gives the matching lower order (Omega(sqrt V,arepsilon^{-1/4})), provided its explicit finite-extrema inverse realization is retained. Thus the primitive-metric entropy order is (Theta(sqrt V,arepsilon^{-1/4})) in that fixed-(V) asymptotic regime.

The response lower bound remains separate: it requires query witnesses and a positive lower density on the packing shell.

## Reachable representative: still open

The decoded block centers use horizontal rescaling and blockwise profile corrections. They are not claimed to be reachable play profiles. The reverse segment-constant construction remains a separate candidate for a reachable representative with variation (O(V)). Exact play recurrence realization, exact final load/tail, and preservation of the hard same-(V) budget remain open.

## Status

- Pair-compensation bottleneck: replaced by a cumulative-sign code with finite alphabets.
- No-(sqrt{log}) primitive entropy upper exponent: established at proof-skeleton level; formal constants and endpoint conventions should be frozen in the theorem.
- Matching primitive lower exponent: retained subject to the finite-extrema inverse construction.
- Reachable decoder and same-(V) projection: OPEN.
- Operational speedup: not established.

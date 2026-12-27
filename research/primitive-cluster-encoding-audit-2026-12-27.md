# Primitive-metric cluster encoding: completed finite-shell code and remaining decoder gap

Date: 2026-12-27

## Audit result

The pair-compensation proposal is unnecessary. A cumulative-sign code gives a finite-shell primitive cover with no per-breakpoint \(\log(1/\varepsilon)\) charge. The key is to quantize three *monotone cumulative lengths* separately: lengths spent at slope \(+1\), slope \(-1\), and slope \(0\). This handles unequal segments, clustered breakpoints, short segments, and an unpaired terminal segment without pairing.

The proof below constructs ambient block centers. It does **not** establish that those centers are reachable play profiles.

## 1. Finite-block profile code

Fix a shell \([a,2a]\) and block \(I=[b,b+L]\), \(L\le W\). Split the profile into maximal affine pieces with slopes \(\sigma_r\in\{-1,0,+1\}\), lengths \(\ell_r\le W\). Let \(P,N,Z\) denote the cumulative lengths of the positive-, negative-, and zero-slope pieces.

Set \(\eta=\varepsilon_0/W\), where \(\varepsilon_0\) is a working tolerance. At every segment endpoint quantize each cumulative coordinate downward:
\[
\widehat P=\eta\lfloor P/\eta\rfloor,\quad
\widehat N=\eta\lfloor N/\eta\rfloor,\quad
\widehat Z=\eta\lfloor Z/\eta\rfloor.
\]
For a segment of a given slope, its decoded length is the increment of the corresponding quantized cumulative coordinate. It is nonnegative, and its integer alphabet has at most \(2+\lceil W/\eta\rceil\) symbols. Each decoded segment length differs from its original length by less than \(\eta\).

At every corresponding segment endpoint:
- horizontal cumulative length error is less than \(3\eta\);
- vertical profile-value error, excluding the block-start value, is less than \(\eta\).

Encode the block-start profile value to error at most \(\eta/2\). The decoded polygonal path has total horizontal length \(\widehat L\) satisfying \(0\le L-\widehat L<3\eta\). If \(L\ge6\eta\), rescale its horizontal coordinate by \(L/\widehat L\) to fill the original block. The endpoint correspondence moves by at most \(6\eta\): the unscaled endpoint discrepancy is at most \(3\eta\), and the rescaling adds at most \(3\eta\), since \(\widehat L\ge L/2\). Corresponding vertical values differ by at most \(3\eta\). The original profile is 1-Lipschitz, so at the same physical coordinate the decoded ambient profile obeys
\[
\|\alpha-\widehat\alpha\|_{L^\infty(I)}\le 9\eta.
\]
If \(L<6\eta\), use a constant center; its error is at most \(6\eta\). Zero-slope pieces are included through \(Z\). Zero decoded segment lengths are simply collapsed; the decoded vertical path is constant across such a collapsed piece, so the endpoint correspondence remains well-defined.

At a block boundary, the decoded endpoint profile value is within \(9\eta\) of the true value. Encode a correction from a fixed finite alphabet (for example, a bounded integer multiple of \(\eta\)) to reset the next block-start error to at most \(\eta/2\). Encode the first shell-start profile value once, at \(O(\log(2+a/\eta))\) bits. Use a reserved delimiter symbol to terminate each block; this avoids a separate variable-length block-count code.

If \(k_a\) is the number of genuine breakpoints in the shell and \(M=\lceil a/W\rceil\), the total number of segment chunks is at most \(k_a+M+O(1)\). Each chunk and delimiter costs \(O(\log(2+W/\eta))\) bits. Thus the profile-code cost is
\[
O\!\left((k_a+M)\log(2+W/\eta)+M+\log(2+a/\eta)\right).
\]

## 2. Primitive correction without cumulative error

For block \(I_j=[b_j,b_{j+1}]\), define
\[
E_j=\int_{I_j}(\alpha-\widehat\alpha)\,dh.
\]
The block profile estimate gives
\[
|E_j|\le 9W\eta=9\varepsilon_0.
\]
Let \(S_j=\sum_{i<j}E_i\), and quantize \(S_j\) to the \(\varepsilon_0\)-grid:
\[
q_j=\operatorname{round}(S_j/\varepsilon_0),\qquad q_0=0.
\]
Encode the differences \(q_{j+1}-q_j\), not the absolute \(q_j\). Since each \(E_j=O(\varepsilon_0)\), these differences lie in a fixed finite integer alphabet.

Encode the shell-start primitive \(A(a)\) once to error at most \(\varepsilon_0/2\). On block \(I_j\), define the ambient primitive center by
\[
\widehat A(b_j+t)=\widehat A(b_j)
+\int_{b_j}^{b_j+t}\widehat\alpha(h)\,dh
+\frac{t}{L_j}\varepsilon_0(q_{j+1}-q_j),
\quad 0\le t\le L_j.
\]
At block boundaries the cumulative primitive error is at most \(\varepsilon_0\), because \(S_j-\varepsilon_0q_j\) is at most \(\varepsilon_0/2\) and the shell-start error is at most \(\varepsilon_0/2\). Inside a block, the partial integral error is at most \(9\varepsilon_0\), and the linear correction is at most \(10\varepsilon_0\). Hence
\[
\sup_{H\in[a,2a]}|A(H)-\widehat A(H)|\le C\varepsilon_0
\]
for an absolute constant \(C\) (a conservative value \(21\) suffices). Run the code with \(\varepsilon_0=\varepsilon/C\) to obtain target primitive error \(\varepsilon\). This changes only absolute constants and adds only a constant to the logarithmic alphabet size.

The primitive center is an ambient table: its derivative includes the blockwise linear correction and need not be a reachable play profile.

## 3. Shell bit count and dyadic sum

Choose
\[
a_*=\sqrt V\,\varepsilon^{1/4},\qquad
W=\frac{a^2}{V},\qquad
\eta=\frac{\varepsilon_0}{W}.
\]
For \(a\ge a_*\), \(W\ge\sqrt\varepsilon\), and
\[
\frac{W}{\eta}=\frac{W^2}{\varepsilon_0}
\asymp \frac{a^4}{V^2\varepsilon}.
\]
The retained-breakpoint budget gives \(k_a\le V/a\), while \(M=O(a/W)=O(V/a)\). Therefore
\[
B_a\le C\frac Va
\left[1+\log\left(2+\frac{a^4}{V^2\varepsilon}\right)\right]
+C\log\frac{(2+a)^2}{\varepsilon}.
\]
For dyadic shells \(a=2^j a_*\),
\[
\frac{a^4}{V^2\varepsilon}=2^{4j},\qquad
B_a\le C\sqrt V\,\varepsilon^{-1/4}2^{-j}(1+j)
+C\log\frac{(2+a)^2}{\varepsilon}.
\]
The leading series converges:
\[
\sum_{j\ge0}2^{-j}(1+j)<\infty.
\]
The shell-start overhead sums to \(O(\log^2((2+V)/\varepsilon))\).

For \(a<a_*\), use the audited second-difference grid for the primitive with spacing \(2\sqrt{\varepsilon_0}\). Its cost per shell is \(O(a/\sqrt\varepsilon+\log(2/\varepsilon))\); summing the geometric shells gives \(O(\sqrt V\,\varepsilon^{-1/4}+\log^2((2+V)/\varepsilon))\). The initial interval \([0,\sqrt\varepsilon]\) is handled by the zero primitive center, with error at most \(\varepsilon/2\).

Consequently, for the declared finite-piecewise-affine scalar-play class, virgin state, breakpoint budget \(\sum_i h_i\le V\), and common zero tail \(H_{\max}\le V\),
\[
\boxed{
\log N_P(\varepsilon)\le
C\left[
\sqrt V\,\varepsilon^{-1/4}
+\log^2\frac{2+V}{\varepsilon}
\right].
}
\]
The existing reachable bump packing gives
\[
\log N_P(\varepsilon)\ge c\sqrt V\,\varepsilon^{-1/4}
\]
subject to its explicit finite-extrema inverse realization and the same variation convention. For fixed \(V>0\) as \(\varepsilon\downarrow0\), the logarithmic overhead is lower order, giving
\[
\log N_P(\varepsilon)=\Theta(\sqrt V\,\varepsilon^{-1/4}).
\]

This is a primitive-metric statement. A response lower bound still requires the query witnesses and a positive lower density on the packing shell.

## 4. Reachable representative: separate and still open

The block code uses horizontal rescaling, block-start corrections, and a linear primitive correction. Its decoded profile/table is not asserted to be a finite play profile. Thus it closes the ambient primitive-cover problem, not the physical-history decoder problem.

The reverse segment-constant construction remains a candidate for a reachable representative with variation \(O(V)\). Still to prove:
1. exact reconstruction by the play overwrite recurrence, including the initial and final load;
2. exact tail-state matching;
3. a uniform primitive-distance bound from the decoded ambient table to the reconstructed reachable profile;
4. explicit breakpoint/variation accounting, including shell and block joins;
5. whether the hard original budget \(V\), rather than \(C V\), can be preserved.

No operational speedup follows without encode/decode/query costs, anchor amortization, and an empirical ABSTAIN rate.

## Status

- Pair-compensation lemma: retired; replaced by the three-cumulative-coordinate construction.
- Finite-shell ambient primitive code: proved at the stated constant-factor level.
- No-\(\sqrt{\log}\) primitive entropy upper exponent: established under the declared finite-profile assumptions and shell accounting.
- Matching primitive lower exponent: retained with the explicit finite-extrema reachability qualification.
- Reachable decoder and exact same-\(V\) projection: OPEN.
- Response lower bound and wall-clock payoff: OPEN / unverified.

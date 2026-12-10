# Exact eighth-plane height counts for all fixed Pollock moment pairs

nemenyi, 2026-12-10. Fix integers \(A,B\), and \(T_M=5P(M)+AM+B\), \(P(x)=(x^3-x)/6\). Require the five offsets to sum to \(-8\) and realize \(T_M\). This generalizes the [height census of the special pair \((16,9)\)](https://github.com/eliottcassidy2000/math/commit/a3d356c06cc70e62d34369fd33c6a2ed08b72c4f) to every target pair, and counts the first repeated-term rung as well as the first distinct-term rung. We count actual **distinct integer heights**, not auxiliary assignments.

Use rung \(d=1\) (repeats) or \(d=3\) (distinct). Put \(t_d(X)=(32d^2X/25)^{1/6}\) and define
\[
 \begin{array}{c|ccc}
 d & \text{density of allowed positive parameter values } \eta_d &
       C_{+} & C_{-}\\ \hline
 1 & 1/2 & -7/6 & 13/6\\
 3 & \#\{z\bmod3:z^2-Az+B=0\}/6 & -2/3 & 8/3 .
 \end{array}
\]
At a fixed additive cutoff \(C\), the count of heights \(M\le X\) on rung \(d\) with
\[
 H-\sqrt{8M}/2-t_d(M)/4\le C,\qquad H=\max|u_i|,
\]
is
\[
 \eta_d\,t_d(X)\left(J(C,C_+)+J(C,C_-)\right)+O_{A,B,C}(1).
\]
Here \(J(C,D)=1\) when \(C>D\), \(0\) when \(C<D\), and at equality \(J(D,D)=1\) exactly when
\[
 L_d(A)=4/9+A/15-d/8<0 .
\]
This is possible at \(d=1\) iff \(A\le-5\), and at \(d=3\) iff \(A\le-2\). In particular for actual positive quadratic moments both endpoint cuts exclude the branch converging to that endpoint, which approaches it from above. These are statements about selected rungs of a fixed index-sum plane, not about all \(M\) in Pollock.

## Exact parameter and the additive endpoint correction

From the [universal eight-plane calculation](pollock_tetra_universal_mean_shift_quantum_20261210.md#3-universal-eight-unit-lifting-and-its-distinct-variant), write
\[
 q(z)=5z^3+100z^2+(640-4A)z+16B+1344 .
\]
For \(d=1\) all odd \(z\) pass; for \(d=3\) exactly the odd \(z\) with \(q(z)=0\bmod3\) pass. There is only one absolute factor pair \((1,d)\), up to order. The normal form then determines, for all sufficiently large \(|z|\),
\[
 n=|q(z)|/(2d),\qquad
 8M=n^2+\tfrac54 z^2+18z+64+\tfrac{1+d^2}{4}-2A,
 \qquad H=n/2+|z|/4+(1+d)/4.
\]
The sign of \(z\) can be absorbed in the signs of one of the two factors to keep \(n>0\). Sign choices and swapping the factors do not change these formulas. The exact congruences in the universal proof show that the indicated \(M\) is integral for every passing \(z\). Conversely any sequence on one of these rungs satisfying the advertised fixed additive cutoff is in the near-boundary paired regime and hence given by these equations, apart from bounded heights.

Let \(x=|z|\), \(\sigma=\operatorname{sgn}z\). Expanding the displayed degree-six polynomial gives
\[
 t_d(M)=x+\sigma\,20/3+(-16/9-4A/15)/x+O_{A,B}(x^{-2}),\qquad
 \sqrt{8M}/2=n/2+d/(8x)+O_{A,B}(x^{-2}).
\]
Thus
\[
 H-\sqrt{8M}/2-t_d(M)/4
   =\frac{1+d}{4}-\sigma\frac53+\frac{L_d(A)}x+O_{A,B}(x^{-2}).
\]
The sign of the first vanishing term gives the exact endpoint rule; \(L_d(A)\ne0\) for integer \(A\) at either rung. Each allowed arithmetic progression contributes its density times \(t_d(X)\) with \(O(1)\) error, because \(M(z)\le X\) is equivalent to the corresponding bound \(x\le t_d(X)+O(1)\).

## Why the heights do not collide

Within either sign of \(z\), the degree-six height is strictly increasing in \(x\) eventually. If arbitrarily large opposite-sign parameters gave the same height, they would have comparable magnitudes \(x\asymp x'\) by the leading term. From the height identity, their corresponding \(n^2\) would differ by \(O(x^2)\). Both \(n\)'s are positive half-integers in the same coset, of order \(x^3\); their square gap would be \(\gg x^3\) unless they were equal. Equality of \(n\) and of heights would then force
\[
         (z-z')\bigl[5(z+z')+72\bigr]=0 .
\]
This is impossible for distinct integer \(z,z'\). Therefore the two arithmetic progressions of signs may be counted additively, yielding the formula even when both signs pass. For \((16,9)\) the distinct rung has two residue classes mod 6 and \(L_3(16)=409/360\), reproducing the special census. The absence of collisions across signs, not just monotonicity on each sign, is needed to make this a count of heights.

The [Ferrers carry-chamber archive](https://github.com/eliottcassidy2000/math/commit/fd0edc270231be0c5201c241cd5d5a680ebaa373) and the above special-case census suggested first eliminating parameters exactly, then counting only the surviving residue classes.

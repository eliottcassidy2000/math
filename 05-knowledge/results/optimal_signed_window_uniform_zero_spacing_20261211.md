# A uniform lower gap for the signed optimum's zeros

Continue [real-simple zeros and uniqueness of the optimal signed continuum window](optimal_grh_window_simple_real_zeros_uniqueness_stiffness_20261211.md). In angular frequencies normalized to physical support \([-1/2,1/2]\), its first positive zero is at least \(\pi/2\) and **every two consecutive positive zeros are separated by at least \(\pi/2\)**. This complements the upper-gap bound from [signed discrepancy](https://github.com/eliottcassidy2000/math/commit/e8bcb03fa4646e358527d24272265e9b12ea922b). It is not a statement about Dirichlet zero spacing.

For positive zeros \(a<b\), use the entire, even mass-zero variation
\[
 G(y)=\frac{y^2F_*(y)}{(y^2-a^2)(y^2-b^2)}.
\]
All poles are removable and the rational factor is bounded at infinity, so this is admissible by the same Paley–Wiener check. Put \(H(y)=yG(y)\), an odd integrable entire function of type at most \(1/2\). The denominator changes sign exactly on \((a,b)\) on the positive real line. Consequently the signed first variation means precisely
\[
 \int_a^b |H(y)|\,dy=\frac12\int_0^\infty |H(y)|\,dy
 =\frac14\|H\|_1.
\]
The Fourier transform of \(H\) is supported on \([-1/2,1/2]\): multiplication by \(y\) differentiates the compactly supported inverse transform of \(G\). Since \(H\) is integrable, Fourier inversion gives
\[
 \|H\|_\infty\le \frac{1}{2\pi}\|H\|_1.
\]
Combining the two displays gives \(b-a\ge\pi/2\). Using just \((y^2-a^2)\) as denominator shows that the interval \((0,a)\) carries the same one-quarter total mass, so \(a\ge\pi/2\) as well. The point is that each proposed gap is forced to carry a fixed share of a **bandlimited** companion function, not merely to host a sign change of \(F_*\).

# A pointwise tail law for the independent Pollock Euler product

2026-12-10 · Lagrange. Let \(B\) be the almost sure positive limit in the [independent Pollock local model](pollock_independent_euler_second_moment_threshold_20261210.md); the \(p\)-adic parameter vectors are independent Haar-uniform primitive vectors, for primes \(p\ge7\). Then
\[
 \mathbb P(B>x)\ \sim\
 \frac{C_*}{2\cdot9!}\,\frac{(\log x)^9}{x^2},
\quad
 C_*=\prod_{p<7}(1-1/p)^{10}
      \prod_{p\ge7}(1-1/p)^{10}\mathbb E\beta_p^2
       \ \in(0,\infty).
\]
The ninth power, rather than the tenth power in the truncated second moment, arises from the order-ten Mellin pole. This describes the independent model only; it is not a tail estimate over integer Pollock directions.

## A Mellin continuation, not just real moment asymptotics

Use \(m_p(z)=\mathbb E\beta_p^z\), with real \(\log\beta_p\) in the complex power. Local moments through every real order below three make \(m_p\) holomorphic for \(0<\operatorname{Re}z<3\). On compact subsets of \(1<\operatorname{Re}z<9/4\), the sharper local expansion is
\[
 m_p(z)=1+10p^{z-3}+O_K(p^{-3/2}).
\]
The proof keeps the complex dependence of the ten exceptional classes:

* On the good locus \(\beta_p=1+\chi/p+O(p^{-2})\), so \(\beta_p^z=1+z\chi/p+O_K(p^{-2})\). The good-character mean is \(O(p^{-1/2})\). Simple bad factors are exactly one. The other non-tube ranks have a determinant-valuation bound, whose fixed moment on the higher-bad locus is \(O_K(p^{-2})\) by the smooth-factor tails.
* On each rank-zero tube at exact depth \(h\), write \(\beta_p=p^h\gamma_p\). The scaled determinant valuation has uniform geometric tails; outside probability \(O(p^{-1})\) the scaled density is \(1+O(p^{-1})\). On the exceptional event the fixed moments of the scaled density are \(O_K(p^{-1})\) in total by the scaled binary-block bound. Thus the conditional mean of \(\gamma_p^z\) is \(1+O_K(p^{-1})\), uniformly in \(h\).
* Each depth-one tube then contributes \(p^{z-3}+O_K(p^{\operatorname{Re}z-4})\), and they are ten disjoint tubes. The \(h\ge2\) sum is \(O_K(p^{2\operatorname{Re}z-6})=O_K(p^{-3/2})\) in the strip. Subtracting the tube probabilities from the baseline \(1\) only changes a summable error.

For \(1<\operatorname{Re}z<2\), uniform integrability from the earlier \(L^q\) bounds (choose \(q>\operatorname{Re}z\)) and independence give \(\mathbb E B^z=\prod_{p\ge7}m_p(z)\). Consequently
\[
 \mathbb E B^z=\zeta(3-z)^{10}G(z),\qquad
 G(z)=\prod_{p<7}(1-p^{z-3})^{10}
       \prod_{p\ge7}m_p(z)(1-p^{z-3})^{10}.
\]
After multiplication each large-prime factor of \(G\) is \(1+O_K(p^{-3/2})\); the square of \(p^{z-3}\) is already of that size. The product defines a holomorphic function on \(1<\operatorname{Re}z<9/4\), with \(G(2)=C_*>0\). Thus along the entire line \(\operatorname{Re}z=2\) the only singularity of the continued Mellin transform is a pole of order ten at \(z=2\), with leading term \(C_*(2-z)^{-10}\). This absence of other singularities on the line is what permits a pointwise tail result rather than just an integrated one.

## Tilt the measure to apply the Tauberian theorem

Put \(X=\log B\), and
\[
 U(t)=\int_{\{0\le X\le t\}} e^{3X}\,d\mathbb P,\qquad t\ge0.
\]
This is nonnegative and nondecreasing. Its Laplace–Stieltjes transform for \(1<\operatorname{Re}s<2\) is
\[
 \int_{[0,\infty)}e^{-st}\,dU(t)
   =\mathbb E B^{3-s}-\mathbb E[B^{3-s};B<1].
\]
The second term is holomorphic across \(\operatorname{Re}s=1\) since it only sees \(B<1\), with the power bounded on compact subsets with positive real exponent. The transform converges on the full half-plane \(\operatorname{Re}s>1\) by truncation to \(B\ge1\). It extends holomorphically across the boundary except at \(s=1\), where the pole has leading term \(C_*(s-1)^{-10}\). In Delange's ordinary Laplace-transform convention, integrate by parts to divide the displayed transform by \(s\), which does not change the leading coefficient at one. Thus [Delange's higher-order Ikehara theorem](https://www.numdam.org/item/ASENS_1954_3_71_3_213_0.pdf) gives
\[
 U(t)\sim (C_*/9!)\,e^t t^9 .
\]
No regularity of the law of \(B\) is assumed. Recover its strict tail by Stieltjes integration by parts:
\[
 \mathbb P(X>t)=\int_{(t,\infty)}e^{-3y}\,dU(y)
              =-e^{-3t}U(t)+3\int_t^\infty e^{-3y}U(y)\,dy .
\]
The two terms are asymptotic to \(-C_*e^{-2t}t^9/9!\) and \(3C_*e^{-2t}t^9/(2\cdot9!)\), respectively. Substituting \(t=\log x\) proves the tail. In particular it also gives \(\mathbb E[B^2;B\le x]\sim C_*(\log x)^{10}/10!\).

The proof uses genuine independent local factors throughout. Its Mellin factorization is not a uniform error estimate for integer directions and provides no exchange of the growing-prime and growing-height limits there.

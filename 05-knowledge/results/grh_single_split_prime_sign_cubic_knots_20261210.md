# One split-prime sign at cubic knots detects all Dirichlet conductors dividing q

December 10, 2026. This is a new arithmetic **criterion**, not a proof of its sign. It joins the [prime ramp and short-window energy](https://github.com/eliottcassidy2000/math/commit/2fc1e417a1442fa7ac89f373953b635eca4e3cbc) to the [one-sided Landau sign mechanism](https://github.com/eliottcassidy2000/math/commit/1066fa479324892bbf62a978d9ade6f62ba29348). The test measures no character phases or squared energies. The only prime labels it reads are \(p\equiv1\bmod q\), the split primes of the cyclotomic field. The conductor cost is in the smoothing width, not the size of the allowed \(\sqrt X\) margin.

## Statement and rational filter

Fix \(q\ge2\), and set
\[
 C_q(X)=\sum_{p\equiv1\bmod q}\log p\,(1-p/X)_+.
\]
For sufficiently large absolute constants choose \(N\asymp\log(q+3)\), \(K\asymp N\sqrt{\log(q+3)}\), both integers. Put \(r=(1+1/N)^2\) and let \(D_a C(X)=C(aX)\). Define the rational finite operators
\[
 P=(D_4-2)^2(4-D_4),\qquad
 B=\frac1K\sum_{j=0}^{K-1}r^{-j/2}D_{r^j},\qquad S_q(X)=P B^2 C_q(X).
\]
The following are equivalent:

1. Every primitive Dirichlet character of conductor dividing q satisfies RH (including \(\zeta\)).
2. At \(X=m^3\) for every sufficiently large integer m, the sign
\[
       S_q(X)+\tfrac12\sqrt X\ \ge 0
\]
holds.

One may replace each log of a prime by a rational approximation of absolute error at most \(X^{-2}\), and \(\sqrt X\) by its integer floor, giving an actual integer comparison after clearing denominators. Choosing all rounded logs on a common binary grid is sufficient. The constants in N,K and the half-unit margin are absolute; the starting point of the eventual test may depend on q. The greatest prime cutoff is \(4^3 r^{2K-2}X = X\exp(O(\sqrt{\log(q+3)}))\). The two moving averages combine into a triangular convolution, so only \(O(K)\) different cutoffs are used.

## Why the same filter kills the central zero and does not miss an off-line zero

At Mellin variable s the multiplier is
\[
 H(s)=(4^s-2)^2(4-4^s)\left(\frac1K\sum_{j=0}^{K-1}r^{j(s-1/2)}\right)^2 .
\]
The factor at s=1 cancels the pole. The double factor at \(s=1/2\) discards the central zero with its full multiplicity and also the leading prime-square term. On the real interval \(1/2<s<1\) the multiplier is strictly positive. More generally it has **no zeros** in that open vertical strip: the geometric average has its zeros only when \(|r^{s-1/2}|=1\), and the other roots are also on the strip boundaries.

On the critical line \(|(4^s-2)^2(4-4^s)|\ll\min(|\Im s|^2,1)\). Put \(L=K\log r\). In \(|\gamma|\le N\) the average is bounded by \(\min(1,C/(L|\gamma|))\); this follows from the geometric sum, since \(|\gamma|\log r/2\le1\). Its square therefore combines with the double central factor to give an \(O(L^{-2})\) multiplier at every ordinate in that band. For larger ordinates use the trivial bound 1 for the average. By the standard [uniform Dirichlet zero count](https://personal.math.ubc.ca/~bennett/BeMaObRe-MathComp-2021.pdf), dyadic summation gives, for each primitive constituent,
\[
 \sum_\rho (1+|\Im\rho|^2)^{-1}\ll\log(q+3),\qquad
 \sum_{|\Im\rho|>N}(1+|\Im\rho|^2)^{-1}\ll\frac{\log(q(N+2))}{N}.
\]
The same statements for the zeta constituent follow from its classical zero count. Hence on GRH the sum of the magnitudes of the normalized Riesz residue coefficients is at most
\[
 C\left(\frac{\log(q+3)}{L^2}+\frac{\log(q(N+2))}{N}\right).
\]
Make this at most \(1/8\) by the absolute constants in N,K.

## Forward implication, using only primes

First use the analogous ramp over prime powers with \(\Lambda(n)\mathbf1_{n\equiv1\bmod q}\), whose generating series is the average of \(-L'/L(s,\chi)\) over all \(\chi\bmod q\). The once-integrated explicit formula has nontrivial zero terms \(-m_\chi(\rho)X^\rho/(\rho(\rho+1))\) and the principal term at 1, all averaged by \(1/\varphi(q)\). Applying the multiplier cancels the latter. Absolute convergence of the zero sum follows from the counting bound; the remaining terms are \(O_q(1+\log^2 X)\) for the fixed filter. For example shift the integrated Perron contour to \(\Re s=-1/2\): finite imprimitive Euler corrections have poles on zero real part and give an absolutely convergent nonzero-ordinate residue series, and poles at zero contribute only powers of \(\log X\). Equivalently one can remove the finitely many imprimitive Euler factors in arithmetic coordinates with \(O_q(\log X)\) cost before filtering.

To pass to primes, higher prime powers beyond squares cost \(O_q(X^{1/3}\log^2 X)\). The square term before filtering is \(b_q\sqrt X+o_q(\sqrt X)\) for a constant \(b_q\): use the fixed-modulus prime number theorem in each class with square congruent to 1 and partial summation of the ramp \(1-p^2/X\). This does not require RH for any other characters. The central factor kills \(b_q\sqrt X\) exactly, so passing to primes costs \(o_q(\sqrt X)\). After inserting the residue estimate, the tested sign has a strict margin for all large X, even before restricting to cubic knots or using rational rounded data.

## Converse, including exceptional real zeros

For \(\Re s>1\) the cutoff Mellin transform of \(S_q(X)\) equals
\[
 \frac{H(s)}{s(s+1)\varphi(q)}\sum_{\chi\bmod q}-L'/L(s,\chi)
\]
up to a function holomorphic in \(\Re s>1/2\). The difference consists of prime powers, whose series converges absolutely there, and integrals over bounded ranges from the finite dilations. This expression extends meromorphically in that half-plane. Every zero in the open strip gives a genuine pole: at a shared zero the orders add with the same sign, the Mellin multiplier does not vanish, and imprimitive local factors have no zeros there. At a real zero \(1/2<s<1\), the residue has strictly negative sign because the multiplier and \(s(s+1)\) are positive.

To use a sign known only at cubes, multiply the sign expression by X. Each prime term becomes \(X\,C_q(aX)=\sum_p (X-p/a)_+\log p\) with the same congruence filter. Across a cubic gap of width \(h=O(X^{2/3})\), its deviation from the chord is at most \(O_q(h(h+1)\log X)\): only the \(O_q(h+1)\) knots inside the interval can curve the ramp, and their weights are \(O_q(\log X)\). After division by X this is \(O_q(X^{1/3}\log X)=o(\sqrt X)\). The smooth compensator \(X^{3/2}/2\) also has negligible chord error. Rational rounding changes the tested sign value by \(O_q(1)\), since there are \(O_q(X)\) prime labels. Thus the hypothesized cubic signs, even with rounding, imply \(S_q(X)+\sqrt X\ge0\) for all large real X.

Apply Landau's positivity argument to that last eventually nonnegative function (discard its bounded initial interval). The extra square-root term has no pole to the right of \(1/2\). If an off-line pole exists there, the convergence abscissa is at least its real part and at most 1 by Chebyshev. Positivity forces a real singularity at the abscissa. The displayed meromorphic expression is regular at 1 and at every other real point to the right of \(1/2\) except real zero poles. Every such pole has negative residue, so from the right the transform would tend to minus infinity, impossible for the Mellin transform of a nonnegative tail. Hence no off-line zero exists to the right of \(1/2\), and the functional equations exclude one to the left. The argument identifies which arithmetic sign would suffice; it does not prove it unconditionally.

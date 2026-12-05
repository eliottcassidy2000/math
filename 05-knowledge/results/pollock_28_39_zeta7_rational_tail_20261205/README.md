# 28, 39, and a single-value Hankel pencil for zeta(7)

## Three different counts on the eight-leaf chart

The dyadic midpoint trials \(2,4,8\) have ordered flanks \((1,3),(3,5),(7,9)\), with pair sums \(4,8,16\) and total \(28\). In the [prior 39 flag](https://github.com/eliottcassidy2000/math/commit/2b79e1311621a2330032bb4102ba3b5550f74779), the full binary tree has 15 prefixes and \(3\cdot8\) proper ancestor–leaf incidences, of total weight \(8\cdot1+4\cdot3+2\cdot5+1\cdot9=39\). The same eight leaves have \(\binom82=28\) pair interactions, exactly the number of gap factors in the positive Hankel determinant of size eight (each factor is squared). This matches the eight-vertex pair count and nine-vertex free tiling count in the [prior perfect-center 28 note](https://github.com/eliottcassidy2000/math/commit/3847a93a580864770b1027df1aac7f4916f7529e), not the Moore code itself. Numerically 39 minus the flank total is 11, but no isomorphism of the weighted charts follows. For octahedral \(\mathcal O(n)=(2n^3+n)/3\), the minimal term count of 28 is five (\(19+6+1+1+1\)); for 39 it is three (\(19+19+1\)). The minima follow by considering only \(1,6,19\), since the next term is 44.

## The Pollock operation that transfers

Reflected pairs satisfy \(\mathcal O(m+u)+\mathcal O(m-u)=2\mathcal O(m)+4mu^2\). Thus equal-square offsets like \((1,7)\) and \((5,5)\) preserve the four-term sum at a common center. The transferable feature is changing local coordinates while keeping the relevant contribution confined. To surpass the [octavian wheel obstruction](https://github.com/eliottcassidy2000/math/commit/044d33bd236e054f770e04f702a2e9155402b12d), use the rational partial sums \(H_j=\sum_{k=1}^j k^{-7}\), \(H_0=0\), and set
\[
D_h(X)=\det[X-H_{i+j}]_{0\le i,j<h}.
\]
The variable matrix is all ones and has rank one. At \(X=\zeta(7)\) the moments have positive density
\[
w(x)=\frac{(-\log x)^6}{720(1-x)},\quad 0<x<1,\qquad
\int_0^1 x^j w(x)\,dx=\zeta(7)-H_j .
\]
Use the integral unimodular polynomial basis \(1,(1-x),x(1-x),\ldots,x^{h-2}(1-x)\). All but the first basis vector vanish at 1, so the only variable entry is the first diagonal entry \(X\); equivalently the formal functional is the true integral plus \((X-\zeta(7))\operatorname{ev}_1\). Write \(D_h(X)=b_h(X-a_h)\) with \(b_h>0\) and \(a_h,b_h\in\mathbb Q\). The Schur complement shows
\[
\zeta(7)-a_h=\min_{\deg P<h,\ P(1)=1}\int_0^1 P(x)^2w(x)\,dx.
\]
This is genuine single-value isolation and has an independent rational term. It does not by itself control the denominators.

## Exact residual after removing the rational block

Put \(v(x)=(1-x)^5\). The inequalities \(1-x\le-\log x\le(1-x)/\sqrt x\) follow from the logarithm inequality and \(t\le2\sinh(t/2)\) for \(t=-\log x\ge0\). Thus \(v/720\le w\le x^{-3}v/720\). The comparison extremal problem for \(v\), degree at most \(d\), has value
\[
K_d^{-1},\qquad K_d=\sum_{n=0}^d(2n+6)\binom{n+5}{5}^2.
\]
Indeed the shifted Jacobi polynomial \(P_n^{(5,0)}(2x-1)\) has value \(\binom{n+5}{5}\) at 1 and squared norm \(1/(2n+6)\), so Cauchy–Schwarz in the orthogonal expansion gives this endpoint kernel with equality. See [DLMF norm](https://dlmf.nist.gov/18.3) and [endpoint](https://dlmf.nist.gov/18.6). For the upper comparison test \(P=x^2Q\) using the Jacobi optimizer of degree at most \(h-3\). For the lower comparison use degree at most \(h-1\). This gives, for \(h\ge3\),
\[
\frac1{720K_{h-1}}\le\zeta(7)-a_h\le\frac1{720K_{h-3}},
\qquad \zeta(7)-a_h=120h^{-12}(1+O(1/h)).
\]
The raw determinant does decay exponentially in \(h^2\), with log rate \(-\log4\): upper bound use monic rescaled Chebyshev polynomials with supremum at most \(2\cdot4^{-n}\) in triangular Gram orthogonalization; lower bound restrict the positive Vandermonde sum to any \([\epsilon,1-\epsilon]\), compare the weight below with a positive constant, and use the scaled uniform Hilbert determinant, whose log rate is \(\log((1-2\epsilon)/4)\). Let \(\epsilon\downarrow0\). All of that leading quadratic log rate sits in the rational multiplier \(b_h\), not the isolated difference. This is not a denominator lower bound, but it pinpoints why dropping the rational block and citing the raw determinant decay is not an irrationality proof.

## A prime-range improvement, still not sufficient

For \(h\ge2\) set \(M=2h-2\) and treat \(D_h(X)\) as a rational polynomial. At a prime \(p\le h\) a trivial coefficient-clearing exponent is \(7h\lfloor\log_p M\rfloor\). For \(h<p\le M\), only the single reciprocal term \(p^{-7}\) can cause a denominator. Its coefficient matrix is \(1_{i+j\ge p}\), supported on the last \(2h-1-p\) rows and columns. The matrix rank bounds the degree in this reciprocal term; hence exponent \(7(2h-1-p)\) suffices. Multiplying these factors is a rigorous common integer multiplier with logarithm \((21/2+o(1))h^2\) by the prime number theorem, versus \((14+o(1))h^2\) with a blanket lcm power. This upper bound does not establish the decay after coefficient clearing; in fact this particular chosen multiplier is far too large. The minimal divisor of the coefficients could be smaller, and the target is still a positive integer linear form tending to zero under the rationality hypothesis, or a different single-value functional with better arithmetic. Compare the [verified zeta(5) construction](https://isa-afp.org/entries/Zeta_5_Irrational.html), whose prime-dependent bases and archimedean estimate work together. No irrationality result for zeta(7) is claimed.

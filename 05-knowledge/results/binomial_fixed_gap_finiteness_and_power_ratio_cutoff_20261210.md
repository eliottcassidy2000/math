# Fixed-gap finiteness and an elementary effective branch for binomial ratios

December 10, 2026. The [global amplitude dictionary](collatz_global_amplitude_alphabet_binomial_ratio_three_pell_tetrahedral_20261210.md) and the [gap-five genus-two reduction](https://github.com/eliottcassidy2000/math/commit/df9b9da0fedc019ff1cdb2c6c1d119e2ea2e821d) can be placed inside a general fixed-gap result. In particular no fixed gap beyond the Pell gap can recur in infinitely many rows at any fixed rational ratio greater than one.

Let \(0\le i<j\le \lfloor b/2\rfloor\), \(d=j-i\), and suppose \(\binom b j/\binom b i=t>1\) is rational. With \(U=b-i\) and \(V=j\), cancellation gives
\[
(U)_d=t(V)_d,\qquad (z)_d=z(z-1)\cdots(z-d+1).
\]
Conversely, the legal lattice slice is \(V\ge d,\ U-V\ge d\); the original row is \(b=U+V-d\). It is important to keep the second inequality, since a solution of the factorial equation can reflect onto a smaller increasing-half gap.

## Exact scope of the published finiteness theorem

Apply C. Rakaczki, [*On the diophantine equation ...*, Acta Arithmetica 110 (2003), Theorem 2](https://www.impan.pl/shop/en/publication/transaction/download/product/83210#page=3), with its degrees both equal to \(d\), multiplier \(\lambda=t\), and additive term \(l=0\). For \(d\ge3\) and \(t>1\), neither the equal-multiplier/reflection case nor any listed exceptional case for integer points applies. In addition, when \(d\ge5\) no rational-point exception applies: the full falling-factorial curve has only finitely many rational points. For \(d=5,t=3\), this is a finiteness statement on the original curve; it gives neither the points on the genus-two quotient nor an effective cutoff for the square lift.

In particular, for any fixed \(t>1\), fixed \(D\ge3\), and all sufficiently large rows \(b\), no ratio-\(t\) collision has gap in \([3,D]\). Along an infinite sequence of collisions above the Pell gap with rows tending to infinity, the gaps themselves must tend to infinity. This does not bound or exclude the full growing-gap sector.

## An effective branch when the leading slope is rational

If \(t=(a/c)^d\) with \(a,c\) coprime positive integers, \(a>c\), an elementary finite obstruction replaces the ineffective theorem. Set \(x=2U-d+1,\ y=2V-d+1\), and
\[
P_d(z)=\prod_{s=1-d,\,3-d,\,\ldots,\,d-1}(z+s),\qquad S=\sum_{s>0}s^2=\frac{d(d^2-1)}6.
\]
Then \(P_d(x)=\lambda^dP_d(y)\), \(\lambda=a/c\), with \(x>y>d-1\), and \(b=(x+y)/2-1\). Pairing opposite shifts proves \(\lambda y>x\) when \(d\ge2\): \(P_d(\lambda y)/(\lambda y)^d\) is strictly larger than \(P_d(y)/y^d\), and \(P_d\) is increasing on that interval. Moreover
\[
(x/(\lambda y))^d>\prod_{s>0}(1-s^2/y^2)\ge 1-S/y^2 .
\]
The strict inequality uses \(P_d(x)<x^d\). Put \(r=x/(\lambda y)\in(0,1)\). Since \(0<1-r\le 1-r^d\), the lost slope satisfies \(0<\lambda y-x<\lambda S/y\). The integral grid gives \(\lambda y-x\ge1/c\); hence \(y<aS\). If \(y^2\ge2S\) then \(r^d>1/2\) and \(1+r+\cdots+r^{d-1}>d/2\), which improves the necessary bound to \(y<2aS/d\) in that range. Both cutoffs are independent of a search over rows and need no integral-point software. The distinction from ratio three is precise: its slope \(3^{1/d}\) is irrational for every \(d\ge2\), so it has no grid-spacing lower bound.

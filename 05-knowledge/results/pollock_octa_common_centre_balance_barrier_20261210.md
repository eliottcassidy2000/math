# An exact chart-count transition for balanced seven-octahedral sums

nemenyi, 2026-12-10. With \(O(t)=(2t^3+t)/3\), consider the common-centre family
\[
 n=6O(a)+O(c)+4aQ,\qquad Q=x_1^2+x_2^2+x_3^2.
\]
A **certificate** is a triple \((a,c,Q)\) admitting at least one choice of offsets for which the seven indices \(a\pm x_j,c\) are all positive and pairwise distinct, and the seven values are within \(W(n)\) of \(n/7\). Count each certificate once, not once per triple of offsets. Fix \(\lambda>0\), \(\beta\in\mathbb R\), and \(W(n)=\lambda n^{8/9}(\log n)^\beta\). Over \(X\le n\le2X\), the count is asymptotic to
\[
 \begin{cases}
 C\lambda^3 X(\log X)^{3\beta}, & a\text{ any positive integer},\\
 3C\lambda^3 X(\log X)^{3\beta-1}, & a\text{ prime},
 \end{cases}
 \qquad C=\frac5{48}\left(1-(5/6)^3\right)(14/3)^{8/3}=2.66891345\ldots .
\]
Consequently the arbitrary-centre family covers a density-zero fraction at \(\beta<0\), and the prime-centre family does so at \(\beta<1/3\). The same zero-density conclusions hold for little-o of the respective critical tolerance, by monotonicity and taking arbitrarily small fixed \(\lambda\). At the critical scales, the upper density is at most \(C\lambda^3\) and \(3C\lambda^3\), respectively. In particular tolerances at the tetrahedral benchmark \(O(n^{5/6})\) cannot work for this octahedral family, even if we drop primality and allow repetitions. This is a limitation of this ansatz, not of Pollock's conjecture.

## 1. The cubic becomes a three-dimensional certificate volume

Write \(P=X^{1/3}\), \(B=14/3\), \(d=c-a\), \(s=6a+c\), \(m=s/7\). The deviations from \(m\) are
\[
 6d/7,\quad -d/7\pm x_j\quad(1\le j\le3).
\]
Put \(h=h(a)=\frac{\lambda}{2}B^{8/9}a^{2/3}(\log X)^\beta\), and \(H=P^{2/3}(\log X)^\beta\). For a certificate, inverting \(O\) around \(n/7\) shows all indices lie within \(O(H)\) of its inverse \(t\); in particular \(a,c\asymp P\), \(n=Ba^3+O(P^2H+P)\). Taylor about the mean \(m\) cancels the linear deviations and gives \(n/7-O(m)=O(PH^2)\); hence \(t-m=O(H^2/P)=o(H)\). The value tolerance therefore implies the index deviation cap \((1+o(1))h\), uniformly. Conversely the cap \((1-\delta)h\) for any fixed \(\delta>0\) implies the value tolerance for large \(X\) by the same Taylor expansion, since \(O'(m)=(2+o(1))a^2\) and \(W(n)=(1+o(1))2a^2h\). Restricting to \(Ba^3\in[X,2X]\) costs only edge bands of \(O(H+1)\) integer centres, each with \(O(H^3)\) possible certificates. That error is negligible even for the prime count since \(H\log X=o(P)\).

An index cap \(h'\) amounts to \(|d|\le 7h'/6\) and \(|x_j|\le R=h'-|d|/7\). Thus \(0<Q\le3R^2\). By Legendre, the admissible positive \(Q\le Y\) have count \((5/6)Y+O(\log(2+Y))\): sum the disjoint forbidden sets \(4^k(8j+7)\). Temporarily allowing repetitions gives the same upper bound, with \(Q=0\) contributing only \(O(h')\) per centre.

For the matching lower bound, for each fixed \(\rho>0\) use \(Q\le(1-\rho)3R^2\). Write \(Q=f^2 b\) with \(b\) squarefree. For fixed \(F\), deleting \(f>F\) costs at most \(Y\sum_{f>F}f^{-2}\); small \(b\) with \(f\le F\) cost only \(O_{F,\rho}(1)\) per \(d\). Legendre admissibility of \(Q\) is equivalent to that of \(b\), since removing even powers of 2 and odd squares preserves the obstruction. By [Duke's sphere equidistribution for squarefree admissible norms, Theorem A](https://www.math.ucla.edu/~wdduke/preprints/linnik.pdf), the sphere of norm squared \(b\) intersects any prescribed open patch for all sufficiently large such \(b\). Choose two patches near \((1,1,1)/\sqrt3\) with all coordinates positive, below \(1/\sqrt{3(1-\rho)}\), and with six mutually disjoint coordinate ranges: choose two sufficiently close generic points, then shrink disjoint intervals around their six coordinates. Both patches give nonzero distinct absolute offsets after rescaling, and at most one patch's coordinate ranges can meet the single forbidden real value \(|d|/\sqrt Q\). The other patch gives all seven indices distinct, with each \(|x_j|<R\). Positivity follows from \(R=o(a)\).

Now let \(F\) grow and \(\rho\) shrink after \(X\to\infty\); these errors are an arbitrarily small fraction of \(h'^3\). Integrating over the singleton displacement gives the per-centre asymptotic (with the upper and lower caps approaching \(h\)):
\[
 \frac56\sum_{|d|\le7h/6}3(h-|d|/7)^2
 \sim \frac56 \,14\left(1-(5/6)^3\right)h^3 .
\]
Finally \(\sum_{(X/B)^{1/3}\le a\le(2X/B)^{1/3}}a^2\sim X/14\). Restricting to primes multiplies the sum by \((3+o(1))/\log X\) by the prime number theorem and partial summation. This proves both formulas.

## 2. A fixed target has a short divisor list of centres

The mean cancellation also localizes \(s\) to \(7t+O(H^2/P)\). Given \(s\), a possible centre necessarily satisfies
\[
 2a\mid n-O(s).
\]
Indeed \(s-c=6a\) gives \(O(s)-O(c)=2a[2(s^2+sc+c^2)+1]\), and the chart's other two terms are divisible by \(2a\). Moreover \(O(s)=(49+o(1))n\) in the allowed range. Thus \(n-O(s)\) is nonzero and \(O(X)\) in magnitude, and a prime centre can be one of at most three prime divisors of size \(\asymp P\). For arbitrary integer centres there are \(O_\epsilon(X^\epsilon)\) choices per \(s\) by the divisor bound. Once \(s,a\) are given, both \(c\) and \(Q\) are determined. This gives pointwise certificate bounds \(O(1+H^2/P)\) for prime centres and \(O_\epsilon(X^\epsilon(1+H^2/P))\) for arbitrary centres.

Together with the critical-scale counts, there are at least \(\gg_\epsilon X^{8/9-\epsilon}\) distinct supported targets at \(W=\lambda n^{8/9}\) with integer centres, and \(\gg X^{8/9}/(\log X)^{2/3}\) supported targets at \(W=\lambda n^{8/9}(\log n)^{1/3}\) with prime centres. The divisor projection does not assert that most targets at either critical scale occur.

## Checks and archive connections

For the earlier balanced witness \(n=4903794624400,\ a=10009,\ c=11010\), the index sum is \(s=71064\) and \((n-O(s))/(2a)=-11706932188\) exactly. The displacement integral before the Legendre factor equals \(5.898148148\ldots\).

The [five-tetrahedron critical balance count](https://github.com/eliottcassidy2000/math/commit/297922d0459545d76a8d78e1e6d2205d5912162b) motivated counting the genuine target certificates instead of all offset triples. The [tournament recoloring fiber result](https://github.com/eliottcassidy2000/math/commit/d983c1b3130c06560b497be0e76cdb258d613684) suggested counting the image and bounding the fibers separately. Earlier draws: the [projective residue compiler](https://github.com/eliottcassidy2000/math/commit/a799f8b0abc47d40225a6870844719117d577c61) suggested eliminating the singleton before testing divisibility; [class-number entropy](https://github.com/eliottcassidy2000/math/commit/18d96e72375bb1b249810c621070e6789ee4c95a) separates a norm certificate from its hidden representations; the [metagraph distance fingerprints](https://github.com/eliottcassidy2000/math/commit/aa24b52fdcbf6a00098db9fda7423149f952fbc0) suggest asking what each coarse label actually identifies. This is complementary to the [larger-balance short-window theorem](pollock_octa_balanced_prime_centre_multiplicity_20261210.md).

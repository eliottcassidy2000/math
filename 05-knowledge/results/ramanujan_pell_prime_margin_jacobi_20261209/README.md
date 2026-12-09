# Ramanujan's golden unit, shortest rational prime tap, and the Gram endpoint

2026-12-09. Combines [the 0.0006 rectangular margin](../rh_prime_knots_explicit_cutoff_20261208/README.md), [the 0.0049 two-tap margin](../rh_one_family_rational_two_tap_20261209.md), [the Ramanujan phase selector](../schanuel_ramanujan_phase_selector_20261207/README.md), and [the prime operator behind the integer Pick Gram](../grh_real_integer_pick_matrices_20261209/OPERATOR.md). The improved scalar bound still uses the established ordinary RH theorem; the matrix tail estimates do not prove general GRH.

## 1. The actual Pell link sharpens the one-family prime bound

In the two-tap note use r=5/4, z=√r=√5/2, P(X)=[A(rX)−r²A(X)]/(rX), V_a(X)=[P(X)+aP(X/r)]/2. The multiplier has no zeros to the right of 1/2 when a≤z. The available certified numerical budget for X≥r·10^24 is: balanced margin >0.00531, finite-height cost <0.000308, and replacing z by a costs at most 0.1(1−a/z), all in units of √X.

The Pell equation 4u²−5v²=−1 gives rational taps u/v<z. They recur as
\[
(u',v')=(9u+10v,\,8u+9v),\qquad
 1/1,\ 19/17,\ 341/305,\ 6119/5473,\ldots.
\]
This is multiplication of \(2u+v\sqrt5\) by \(9+4\sqrt5=\phi^6\), the square of the same \(\phi^3=2+\sqrt5\) used in the Ramanujan class-invariant line of the repo. The error is exactly \(1/[4v^2(z+u/v)]\). This is a literal unit connection, not an identification of the prime margin with a digit of π.

The shortest rational tap sufficient to leave a certified 0.0050 margin under the conservative 0.000002 rounding budget is instead the **Farey mediant** 180/161. The bounds 19/17 and 161/144 bracket z and have cross determinant 1, so any fraction strictly between them has denominator at least 17+144=161. Every candidate meeting this budget lies between them. The mediant lies below z and meets the budget, checked exactly by \(4u^2<5v^2\) and \(4u^2 50000^2>5v^2 49999^2\). Its cost is about 0.00000192896. Hence \(V_{180/161}(X)>0.0050\sqrt X\) throughout the inherited range. At the same single outgoing family \(X=4p/5\), the corresponding integer sign test is
\[
            2576A(p)-425A(4p/5)-5625A(16p/25)>0
\]
for \(p\ge r^2 10^{24}\). The signed coefficient pattern and the Landau converse are unchanged. No improved starting prime is claimed.

The old 0.0006 and 0.0049 are coefficients in normalized √X tests with different filters and different proven starting heights. Multiplying by the area factor X produces X^(3/2); evaluating X=cp multiplies the corresponding coefficient by c^(3/2) (and other fixed normalization factors if used). They are not two estimates of one constant.

## 2. Three views really see a phase that every pair misses

After normalizing a 3×3 Hermitian Gram's diagonal to one, its determinant is
\[
1-|a|^2-|b|^2-|c|^2+2\Re(abc)
\]
with a,b,c the contact entries read around the loop. Each two-point test sees only a magnitude; cyclic phase survives independent rephasings of the three observers. At all three magnitudes 1/√3, all two-point minors are 2/3 but the determinant equals \(2\cos\varphi/(3\sqrt3)\), where \(\varphi=\arg(abc)\). The sign flips at a literal \(\pi/2\) phase threshold.

For a real normalized triple with correlations cos A, cos B, cos C, A,B,C∈[0,π], the anchored Schur complement gives \(|A-B|\le C\le\min(A+B,2π-A-B)\). The first three triangle inequalities are not enough on the sphere: the wraparound bound \(A+B+C\le2π\) is the additional condition. A certified approximation to π, Ramanujan-style or otherwise, can be used on that bound only when the angle margin exceeds twice the approximation error. Neither this π threshold nor the modular q-series in [Ramanujan's 1914 paper](https://ramanujan.sirinudi.org/Volumes/published/ram06.html) equals a prime-area margin. The operational parallel is to keep the short phase state and a certified residual, rather than replacing the phase by a magnitude.

## 3. Where the prime dilation norm actually lives at finite degree

Use degree at most m in L²([0,1],u^18 du) and let S_n P(u)=P(u/n). Let \(L_m=\binom{m+19}{19}\). The exact endpoint evaluation norm is √19 L_m, and its extremizer is the normalized reproducing kernel at zero. In the Jacobi basis \(\sqrt{2j+19}P_j^{(0,18)}(2u-1)\), its squared norm is
\[
  \sum_{j=0}^m(2j+19)\binom{j+18}{18}^{\!2}=19L_m^2,
\]
by binomial telescoping. The [Jacobi endpoint inequality](https://dlmf.nist.gov/18.14.E2) implies this is also the largest evaluation norm on the interval. Consequently
\[
 \|S_n|_{\deg\le m}\|\le\min(n^{19/2},L_m),\qquad
 \lim_{n\to\infty}\|S_n|_{\deg\le m}\|=L_m.
\]
The first bound is the change of variables; the second is the evaluation bound integrated against the weight; the limit is norm convergence to \(E_0:P\mapsto P(0)\mathbf1\) on the finite-dimensional domain.

There is a two-sided scale estimate \(\|S_n\|\asymp\min(n^{19/2},(m+1)^{19})\) on this space with absolute constants. For m≥1 the normalized endpoint extremizer has its supremum at zero and, by Markov's inequality, stays above half its value for u≤1/(4m²). Integrating its square with weight u^18 on the smaller of that interval and [0,1/n] gives the matching bound. Degree zero is immediate.

There is also an exact Bessel crossover, not just a power-law analogy. If \(n/m^2\to\tau>0\), the limit of \(\|S_n\|/n^{19/2}\) is the square root of the top eigenvalue on [0,4/τ] of the kernel
\[
 \tfrac12\int_0^1 t J_{18}(t\sqrt x)J_{18}(t\sqrt y)\,dt .
\]
Indeed the square of the normalized norm is the largest mass concentration in [0,1/n] of a unit polynomial. Conjugate to unweighted L² by multiplication by u^9 and scale u=x/(4m²). By [Mehler–Heine](https://dlmf.nist.gov/18.11.ii), \(u^9 P_j^{(0,18)}(2u-1)\) tends to \((-1)^jJ_{18}((j/m)\sqrt x)\) uniformly for j/m bounded away from zero and x in a fixed compact interval, interpreting the statement as approximation by the expression at j/m. For smaller j, the endpoint inequality bounds the same quantities by O(((j+1)/m)^18) uniformly there. The rescaled orthogonal-projection kernel thus converges uniformly to the displayed Riemann integral. Restriction to bounded intervals and Hilbert–Schmidt convergence give convergence of the largest eigenvalue; an endpoint moving to 4/τ makes no difference. This is the natural scale of the endpoint optimization, not a claim of a new fractal invariant.

## 4. Remove the least-cost endpoint modes before estimating the primes

For j≥0 write \(E_jP=P^{(j)}(0)u^j/j!\). Taylor and repeated Markov estimates give for J≥1
\[
 \left\| S_n-\sum_{j<J}n^{-j} E_j\right\|
 \le L_m\,\frac{(2m^2/n)^J}{J!}.
\]
Thus the prime tail beyond Y of ΣΛ_K(n)n^(−10) S_n has a rank-at-most-J approximation Σ E_j Σ_(n>Y)Λ_K(n)n^(−10−j), using only further integer prime moments. Its residual norm is \(O(d_K L_m Y^{-9}(2m^2/Y)^J/J!)\) by Chebyshev summation, using Λ_K(n)≤d_KΛ(n). If J>m the remainder is zero. The scale threshold is Y comparable to m², not merely a numerically small entry in a fixed Gram matrix.

The first omitted mode can already have both signs. E_0 has rank one, but E_0+E_0^* has eigenvalues \(1\pm L_m\) on its two-dimensional active span for m≥1: the constant vector and endpoint reproducer have inner product 1 and product of norms L_m. In particular a positive prime coefficient is not a positive operator summand. The pole and gamma terms of the centered GRH test are still essential; subtracting endpoint modes does not prove their full inequality.

The replay checks the exact Farey inequalities and denominator minimality, the Pell recurrence, integer prime-knot weights, and 129 endpoint norm identities.

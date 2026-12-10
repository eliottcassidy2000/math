# A rational ternary dilation removes both area constants

The [positive square-gate area test](riemann_one_sided_integer_area_positive_square_gate_weights_20261210.md) does not need approximations to either \(\pi^2\) or \(\pi^4\). Put
\[
 a(n)=\prod_{p>2,\ p^2\mid n}(1-p^{-2}),\qquad
 A_2(X)=\tfrac12\sum_{n\le X}(X-n)^2a(n),\qquad
 \Phi(X)=A_2(9X)-36A_2(3X)+243A_2(X).
\]
For either fixed sign, RH is equivalent to
\[
 \pm\Phi(m^2)\ \le C_\epsilon m^{5/2+\epsilon}
\]
for every \(\epsilon>0\) and all sufficiently large positive integers \(m\). This is a finite rational comparison of two positive weighted sums. Its exact crossing is \(n=9m^2/5\); no limiting constants need to be supplied to the comparator.

## Why removing the two terms preserves a one-sided test

Let \(T f(X)=f(3X)\). If \(D(X)=A_2(X)-16X^3/\pi^4+2X^2/\pi^2\) is the original centered area, then
\[
 \Phi=(9I-T)(27I-T)D.
\]
The two main terms are killed because they have eigenvalues \(27\) and \(9\). Unlike a generic signed finite difference, this filter has a *positive inverse* on the relevant growth class. For \(r=2,3\), and for \(f(X)=O(X^{3/2})\), the telescoping identity is
\[
 f(X)=\sum_{j\ge0}3^{-r(j+1)}\,[(3^r I-T)f](3^j X).
\]
All coefficients are positive. The unconditional \(D=O(X^{3/2})\) needed here follows directly from the square-gate note's kernel: below \(d=\sqrt X\) each term in \(d^{-2}K(X/d^2)\) is \(O(1/X)\); above it sum \(O(d^{-2})\). The same growth bound holds after applying either filter. Hence any one-sided real bound for \(\Phi\) at exponent \(5/4+\epsilon<2\) transfers back to \(D\), with the same exponent, by the two positive inversions. The original area converse proves RH. Forward, RH gives the two-sided bound for \(D\) and then also for \(\Phi\).

It is enough to check squares. The original \(D''(X)=O(1)\) almost everywhere and \(D'\) is absolutely continuous, so \(\Phi''(X)=O(1)\) as well. Positive linear interpolation across adjacent squares costs \(O(X)\), smaller than the target scale \(X^{5/4}\). This also works at any marked integer knots with consecutive gaps \(O(X^{5/8})\).

## Exact numerator versus exact denominator

For integral \(X\), write \(2\Phi(X)=\sum_n a(n)W_X(n)\). The kernel is
\[
 W_X(n)=
 \begin{cases}
 n(208n-288X),&0<n\le X,\\
 (5n-9X)(27X-7n),&X<n\le3X,\\
 (9X-n)^2,&3X<n\le9X,\\
 0,&n>9X .
 \end{cases}
\]
The first row is strictly negative. The second changes sign only at \(n=9X/5\). Thus \(2\Phi(X)\) is the sum on the upper side minus the absolute sum on the lower side, each with positive rational summands and integer kernel factors. For \(X=m^2\), multiply both by \(\prod_{2<p\le3m}p^2\) to clear every denominator. The area can also be evaluated by the original floor-sum formula after three dilations, using only odd divisors \(d\le3m\).

The choice of dilation is structural: \(3^2(3+1)=36\) is square, so the two intermediate terms factor over the integers and the crossing is rational. No exact comparison with a transcendental main term is hidden in the construction.

An eventual zero-margin sign would be too strong: in fact \(\Phi(X)=\Omega_\pm(X^{5/4})\), including along square knots. If one side were \(o(X^{5/4})\), the same positive inverse would give a one-sided \(o(X^{5/4})\) for \(D\). Its positive Laplace integral would give the corresponding one-sided \(o(t^{3/4})\) for the square-gate residual. The residual has a nonreal Mellin pole from a zeta zero with real part at least \(1/2\), no real poles in that strip, and hence \(\Omega_\pm(t^{3/4})\) by the [same nonnegative-transform argument](prime_wheel_sparse_edge_half_power_and_two_sided_oscillation_20261210.md). In the square-gate transform the extra factor is \(1/(1-2^{-2s-2})\), which is nonzero at those poles. Positive interpolation carries any supposed square-knot one-sided little-oh to the real line; its \(O(X)\) cost is negligible. Thus the correct discrete target really is a quantitative one-sided envelope, not eventual positivity.

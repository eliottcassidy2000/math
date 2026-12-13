# The k−3 reversal cap is sharp with k integer blocks on each side

For every k≥4, two symmetric k-block masks of positive integer widths, with equal width and square sum, have exactly k−3 strict reliability reversals in the equilateral two-error model. The construction uses only k blocks per side; it does not expand the block list by multiplicities. The Rényi crossings can be placed in any k−3 prescribed disjoint open subintervals of (2/3,1). Their reliability crossings need not have the same numerical coordinates.

Start from any k distinct positive rational widths x_i, and choose target width exponents s_1,…,s_(k−3) in the prescribed intervals after doubling those intervals. Add exponents 1 and 2. There is a nonzero real vector c satisfying
[
\sum_i c_i x_i^{s-1}=0
\quad\text{for } s\in\{1,2,s_1,\ldots,s_{k-3}\};
]
these are k−1 homogeneous linear constraints on k unknowns. The exponential polynomial A(s)=Σ c_i exp((s−1)ln x_i) has at most k−1 real zeros counted with multiplicities. Indeed divide by the smallest exponential and differentiate; the constant term drops and Rolle's theorem gives induction on the number of terms (including multiplicities). It is not identically zero by linear independence. All k−1 designated zeros are therefore simple, so A has alternating signs at an ordered set of points in the gaps between the targets and immediately on their two external sides, inside (4/3,2). These points may be chosen to bracket each target in its designated open interval.

The conditions at 1 and 2 say that c is tangent at x to the sphere obtained by intersecting Σy_i=Σx_i with Σy_i²=Σx_i². Choose a smooth curve y(ε) on this sphere with y(0)=x and derivative c. It stays positive for small ε. Then
[
\sum_i y_i(\epsilon)^s-\sum_i x_i^s=\epsilon s A(s)+O_s(\epsilon^2).
]
At the finitely many test exponents, small ε>0 preserves the prescribed alternating signs. Thus the moment constraints are exact, while the crossings are certified by strict inequalities, not by retaining root equations at prescribed irrational points.

Finally, the sphere has a dense set of rational points. A rational parametrization is obtained by taking a line through the rational point x with rational direction d in the rational hyperplane Σd_i=0, and taking its second intersection at
[
x-\frac{2x\cdot d}{d\cdot d}d.
]
Rational directions approximate every real direction in that hyperplane, so the second intersections approximate y(ε) as closely as needed, retaining positivity and all strict inequalities. Scale x and the selected rational point by a common denominator. The signs and equal moments survive, producing integer widths. By the [exact sign-variation transfer and k−3 cap](https://github.com/eliottcassidy2000/math/commit/5830023015f832e34f0bebd25a0a387598c57805), the reliability curves have exactly k−3 reversals. The cap also ensures there are no additional strict power-sum crossings elsewhere in (4/3,2).

This is a sharp statement at fixed block count about the local spectral model, not a global arithmetic theorem.

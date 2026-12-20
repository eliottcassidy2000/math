# The optimal smooth read on any finite interval bank is a period problem

Extend the [two-window optimum](https://github.com/eliottcassidy2000/math/blob/40fd358c87c0dbfc2175a0ddf77671e8d907114c/research/erdos-gilbreath-two-window-optimal-smooth-weight.md) to any union D of k disjoint positive-length intervals I_j=[a_j,b_j], ordered left to right. Use the continuum energy E(f,f)=∫f|D_x|f and V(f)=E(f,f)/(2π) as before.

Set R(z)=prod_j(z−a_j)(z−b_j), S(z)=√R(z) on the slit complement with S(z)~z^k. There is a unique monic real polynomial P of degree k satisfying the k period conditions

    ∫_(a_j)^(b_j) P(x) / √|R(x)| dx = 0,    j=1,…,k.

The optimal profile g is zero off D and, on interval j, has

    g'(x)=−(−1)^(k−j) P(x)/√|R(x)|,   g(a_j)=0.

The sharp smooth mean-to-noise ratio is √(2π M), where M=∫g. The optimal mass can be read at infinity without integrating g: if P(z)−S(z)=γ z^(k−2)+O(z^(k−3)), then **M=πγ**. For k=1 this uses the coefficient of z^−1 and recovers the semicircle. The finite linear system is size k regardless of the eventual read-bank size.

## Proof

The homogeneous period system has no nonzero polynomial of degree at most k−1: an integral zero against each strictly positive weight forces a root in the interior of each interval. So the linear system uniquely fixes the k lower coefficients of a monic P. The same root argument lets P have exactly one simple root in each interval; the sign before that root on interval j is −(−1)^(k−j), hence g is positive inside. The period conditions give g(b_j)=0 as well.

Above I_j the branch S has value i(−1)^(k−j)√|R|. Consequently F(z)=1−P(z)/S(z) has real upper boundary value 1 on every interval and imaginary value −g'(x). Apply Cauchy's formula along the cuts (the inverse-square-root endpoint poles are integrable and their little contours vanish); F tends to zero at infinity and equals (1/π)∫g'(x)/(z−x)dx. This proves |D_x|g=1 on D. Its 1/z coefficient is zero because g vanishes at each endpoint, so the claimed expansion of P−S holds; the 1/z² coefficient is ∫xg'(x)/π=−M/π. The profile is in the supported energy completion by its square-root endpoint behavior. Smooth approximations are obtained by shrinking and mollifying separately on each interval. Finally ∫f=E(f,g) and E(g,g)=M; energy Cauchy–Schwarz gives the sharp constant and uniqueness up to scale.

## Closing a symmetric gap is logarithmically slow

In the two-window case [−b,−a]∪[a,b] the period polynomial is z²−c. The substitution x=b√(1−k₀² sin²θ), k₀²=1−(a/b)², gives c=b² E(k₀)/K(k₀) in terms of complete elliptic integrals. For fixed b and a↓0, the [endpoint expansions](https://dlmf.nist.gov/19.12) give

    M = π b²/2 − π b²/log(4b/a) + O(a²).

So the small missing middle interval costs a logarithmic amount in optimal mass, not an amount proportional to its length. This concerns the continuum smooth statistic only, not adaptive TV or the prime sequence.

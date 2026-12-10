# An integral midpoint statistic removes the log from the binomial collision bound

December 10, 2026. [The curvature bound](harmonic_binomial_ratio_collision_curvature_bound_20261210.md) gave O_R(b^(1/3) log b) collisions at fixed ratio R>1 by treating each gap scale separately. The logarithm can be removed. For every fixed R>1 there are **O_R(b^(1/3))** pairs
    0≤i<j≤floor(b/2),     binom(b,j)=R binom(b,i).
This applies in particular to the [ratio-three amplitude alphabet](collatz_global_amplitude_alphabet_binomial_ratio_three_pell_tetrahedral_20261210.md), even though [the larger gaps remain unclassified](https://github.com/eliottcassidy2000/math/commit/df9b9da0fedc019ff1cdb2c6c1d119e2ea2e821d).

## The rectangle marked by the midpoint

Let d=j−i, let y=b/2−(i+j)/2 be the distance of the two indices' midpoint from the center of the row, and keep the integer
    J=2dy=(j−i)(b−i−j).
In fact J=j(b−j)−i(b−i); it is the difference of a simple discrete quadratic statistic at the endpoints. For fixed b and R, **each prescribed J occurs at most once on the increasing half**. [Gauss independently obtained uniqueness](https://github.com/eliottcassidy2000/math/commit/fade0a99732e0cc96ce0c4fcb33925d0cf05fc24); here is a positive-series proof.

Use f(x)=−log Γ(x+1)−log Γ(b−x+1), and c=b/2+1. The difference of logarithms of binomial coefficients is the integral of
    g(z)=f'(b/2−z)=ψ(c+z)−ψ(c−z)
        = 2 sum_{k≥0} a_k z^(2k+1),   a_k=sum_{n≥0}(c+n)^(−2k−2),
over [y−d/2,y+d/2]. The series follows from the [polygamma formula](https://dlmf.nist.gov/5.15.E1), or by expanding the digamma difference term by term. Every coefficient is positive. The admissible real gaps at fixed J have y=J/(2d), y≥d/2, y+d/2≤b/2. They form an interval, since these constraints are d²≤J and d²−bd+J≤0. On it integrate each monomial. The integral of z^(2k+1) is the sum of positive constants times
    y^(2k+1−2r) d^(2r+1),   r=0,…,k.
At fixed J these are positive constants times d^(4r−2k). Thus the full integral is a strictly convex function of log d: every power contributes a convex exponential, and the terms at k=1 have nonzero exponents ±2 and positive weights. The sum converges throughout the admissible interval, since z≤b/2<c. Swapping d with J/d exchanges the two rectangle factors. The upper integration limit is unchanged and the lower one changes sign, which does not change the integral of odd g. Hence the strictly convex function of log d is even around log(sqrt(J)); it is strictly decreasing on the admissible side d≤sqrt(J). This proves uniqueness, and organizes many different gap scales at once.

## All long gaps share a short interval of J values

The k=0 term in the integral is ψ'(c)J, and all remaining terms are nonnegative. Consequently
    J≤J_0=(log R)/ψ'(c)=O_R(b).
Since d²≤J, all gaps are O_R(sqrt(b)). For d≥b^(1/3) we have y=J/(2d)=O_R(b^(2/3)), so z in the integration interval is at most b/4 for sufficiently large b. Expanding the digamma difference there gives
    0≤g(z)−2ψ'(c)z≤C z³/b³.
For example subtract the first term from 2z/[(c+n)²−z²] in the defining sum and bound the remainder by a constant times z³ times sum_n(c+n)^(−4). Integrating and using ψ'(c)≥1/c gives
    0≤J_0−J
      ≤ O(yd (y²+d²)/b²)
      ≤ O_R(b/d²+d²/b)
      = O_R(b^(1/3)).
Thus only O_R(b^(1/3)) integers J are possible on all long gaps together, and each costs at most one collision by the convexity and reflection proof. There are only O(b^(1/3)) short gaps, each costing at most one collision as f is strictly concave and the endpoint difference strictly decreases in its starting index. The two bounds prove the theorem.

The marked product J is what matters here: after fixing it, geometry becomes convex on log scale, while integrality counts the marks on their original scale. The logarithm in the earlier triangle-area bound came from paying separately for each scale. No larger-gap arithmetic classification is asserted.

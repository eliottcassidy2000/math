# A narrower new strip row has at most one interior minimum along its insertion path

**PROVED for a fixed saturated old strip profile and proportional mass withdrawal.** Follow the [row activation expansion](https://github.com/eliottcassidy2000/math/blob/87dbe5151f1b080010c7db162a6fb54edf283308/research/weil-projective-strip-exact-row-activation-jump.md) beyond infinitesimal mass. Replace a fraction t of the old probability mass by one previously vacant row of height h and density c=φ(h). Scale all old masses by 1−t, retaining their ratios. Let a_i>0 be the old half-widths before scaling, with masses u_i. Consider precisely the range
```
0<t<τ=2c·min(a_i)/(1+2c·min(a_i)),
```
so the new row is narrower than every retained row. The resulting energy E(t) has E'''(t)>0 throughout that range, and E''(t)→−∞ as t↓0. Thus there are at most two stationary points in the range, at most one an interior local minimum. If zero mass is strictly locally stable and an interior improvement occurs, a distinct intervening local maximum separates it from zero. This is a one-dimensional search result, not joint simplex convexity.

## Exact reduction to the insertion variable

Write U(x) for the old slope-log potential and G=∬g(x)g(y) log|x−y| dxdy. After rescaling by the old factor 1−t, the new half-width becomes z=t/(2c(1−t)). Average U over a centered interval of half-width z. Using the [uniform interval potential kernel](https://github.com/eliottcassidy2000/math/blob/f7653ddb82a4d1d395eee0e18ae03c16b6c027c7/research/heraclitus-projective-strip-activation-logarithmic-row-tail.md), the average is
```
U(0) + Σ_(k≥1) [Σ_i u_i a_i^(-2k)] z^(2k) / [(2k)(2k−1)(2k+1)].
```
Indeed differentiating the kernel difference F(x/a_i) gives atanh(x/a_i); integrating its power series, then averaging the power over the centered new interval, gives the coefficient. The series and its derivatives converge locally uniformly in the range z<min(a_i).

The old-old contribution is (1−t)²[G+log(1−t)]. The new-row self term is t²[log(t/c)−3/2]. The cross contribution is 2t(1−t) times log(1−t) plus the displayed mean. The determinant height charges are linear in t. Combining, one obtains a quadratic polynomial P (depending on the old profile and h), plus the following explicitly curved terms:
```
E(t) = P(t) + t² log t + (1−t²)log(1−t)
          + Σ_(k≥1) b_k t^(2k+1)/(1−t)^(2k−1),
b_k = 2 Σ_i u_i a_i^(-2k) / [(2c)^(2k)(2k)(2k−1)(2k+1)] > 0.
```
The third derivative of the log part is 2/t + 2/(1−t) + 2/(1−t)², strictly positive. Each positive series term has nonnegative third derivative, by expanding (1−t)^(-(2k−1)) in powers of t, and local convergence justifies differentiation. The log part's second derivative is 2 log(t/(1−t))+2/(1−t) and tends to −∞; the series contributes O(t) to that derivative at zero. This proves the shape assertions. The case of a stationary tangent zero of E' does not add a strict minimum: a strictly convex derivative has at most a downward and an upward crossing. If E'(0+)>0 yet E(t)<E(0) later on this interval, the derivative must first change from positive to negative, giving the intervening local maximum.

This supplies a certified branch filter for the [nonconvex strip problem](https://github.com/eliottcassidy2000/math/blob/2871e8019efd65d80e48332ee51f48973614647f/research/riemann-projective-strip-no-holes-and-activation-nonconvexity.md): conditional on this path, one need not look for multiple wells while the inserted row stays the narrowest. At τ the series hits its width-order boundary, and the statement makes no assertion about wider rows or simultaneous redistribution of the old masses. It does not identify the least winning height or unrestricted energy.

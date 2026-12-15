# Adaptive widths recover the shifted-rank law in W₂ at the sharp spacing-free order

Let an arbitrary probability law be supported on a known interval [a,b] of length R, with its mean supplied. An exact query at h returns F(h)=E min(h,X). Combining concavity with the [sharp squared-Wasserstein stability bound](https://github.com/eliottcassidy2000/math/blob/50be28671854926c29ac260e5c7ac557bed314be/research/project11-sparse-rank-sharp-wasserstein-all-p.md) gives uniform W₂ error O(R/n) with n adaptive widths. Conversely no deterministic n-query algorithm can improve the order, even at midpoint mean. No atom bound is needed.

**Upper bound.** The endpoint values are known. On each current interval, query its midpoint and compare F there with the chord of the two endpoints. If the gap is at most ε/2, stop refining it; otherwise bisect. The chord gap is nonnegative and concave, vanishing at both ends. Its maximum is at most twice its midpoint value, by drawing the segment from a maximizer to the farther endpoint. Thus the final piecewise-linear chord is within ε of F. It is itself the transform of a law: use its downward slope jumps at the interior knots, add endpoint masses to extend the slopes by 1 and 0 respectively, and use the prescribed endpoint values to recover the same mean. Stability gives W₂≤sqrt(2Rε).

If a dyadic interval of length L is split, its midpoint gap is at most L μ((left,right))/4. Indeed each atom inside contributes a triangle of height at most L/4 at the midpoint, while other atoms are affine there. Splitting therefore requires interior mass >2ε/L. At dyadic level j the number of splits is bounded by min(2^j,R/(2ε·2^j)): the intervals have disjoint interiors. The sum of these bounds is O(sqrt(R/ε)) by splitting the geometric sum at 2^j≈sqrt(R/ε). The number of midpoint queries is at most twice the split count plus one. Taking ε proportional to R/n² gives the asserted W₂ order.

**Lower bound.** Run the algorithm on the uniform law on [a,b]. Between each pair of consecutive sampled widths (including a and b), move the uniform mass of that interval to its midpoint. Call the resulting law ν. It agrees at every queried width because the mass and mean inside each interval are unchanged and the query integrand is affine there. Thus the adaptive transcript is identical. Quantile coupling gives exactly
[
 W_2(\mathrm{Uniform},\nu)^2
   = \frac1{12R}\sum_i L_i^3
   \ge \frac{R^2}{12(n+1)^2}.
]
The identity integrates squared distance to each midpoint, and the inequality is Jensen with at most n+1 gaps summing to R. Any single output therefore has worst-case error at least R/(2√12(n+1)) on the two laws. In particular this lower bound does not require locating just one missed atom: all unqueried gaps can contribute simultaneously.

The comparison here is metric recovery, unlike the [exact sparse hidden-split problem](https://github.com/eliottcassidy2000/math/blob/06c72fc94617d6b4be7e7cab6360f12238144082/research/project11-sparse-shifted-rank-hidden-split-linear-lower-bound.md). It assumes exact numerical queries and recovers a distance law, not marked cells. No uniform exact sparse reconstruction or Gilbreath cap follows.

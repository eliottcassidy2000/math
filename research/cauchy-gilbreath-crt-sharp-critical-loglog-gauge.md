# The sharp log–log gauge threshold for full fixed-mass CRT fibers

For the full cube-spaced fixed-mass readout sets, write s for the exact Hausdorff dimension: s=6/(3k+1) for an order-k additive read (k≥2), and s=6/7 for raw score on a common crossover background. See [Riemann's independent dimension proof](https://github.com/eliottcassidy2000/abstract-structures/blob/b7036bed9f5c4cd1269f002612db6fbf154989f7/abstract-concepts/gilbreath-crt-full-mass-fiber-sharp-dimension.md) and the [first-split argument](https://github.com/eliottcassidy2000/math/blob/7bf6660bfbaafa63859ca20bfe8276e427ea9afc/research/cauchy-gilbreath-crt-exact-full-fiber-moment-dimensions.md). For the gauge

    h_c(r) = r^s exp(c (log log(1/r))²),

its Hausdorff measure is zero when c<c_* and infinite when c>c_*, where

    c_* = 1/(2 log(4/3)).

The boundary c=c_* is not decided. This matches [Euler's score upper gauge](https://github.com/eliottcassidy2000/math/blob/28980607fe60c769f6b2d2329deb7d76a6ae44be/research/euler-gilbreath-crt-critical-hausdorff-gauge.md) with a lower result and extends the threshold to the additive readouts.

## Preserve the logarithm in the branching law

Use the same short-interval prime-count annulus and fixed thinning for a cubic read as in the dimension proof. At residual t write L=log(1/t). The annulus offers at least c₀ t^(−2/3)/L children and their next logarithmic residual is (4/3)L+O(1). Give each child equal conditional probability. Along any path, put α=4/3, let L=L_n at depth n, and write μ_v for the cylinder probability. Multiplication of child-count reciprocals yields

    log μ_v ≤ −(2/3) Σ_(i<n)L_i + Σ_(i<n)log L_i + O(n).

As before, Σ L_i=3L+O(n+L_0). Also L_i=α^i times a factor bounded above and below away from zero, uniformly on the tree, by summing the bounded additive update errors after dividing by α^i. Hence log L_i=i log α+O(1), n=log L/log α+O(1), and Σ log L_i=c_*(log L)²+O(log L). Consequently

    μ_v ≤ K t² exp(c_*(log L)²+O(log L)).

## First-split interval bound at the critical dimension

Use g=k+1 for an additive read or g=3 for score. If an interval of length r meets more than one support point, take the deepest common node of those points and its remaining mass t. The sibling gaps are at least c₁ t^g, so r≥c₁t^g and the interval hits at most O(r/t^g) children. Each child has at most fraction K L t^(2/3) of the node probability. With s=2/(g−2/3), use min(1,z)≤z^s to obtain

    μ(I) ≤ K r^s exp(c_*(log L)²+O(log L)).

When r≤t^((g−2/3)/2), the sibling gap lower bound and this upper bound on r give log log(1/r)=log L+O(1), so μ(I)≤r^s exp(c_*(log log(1/r))²+O(log log(1/r))). When r is larger, instead use μ(I)≤μ_v and r^s>t; the extra factor t absorbs the log–log correction. Singletons have measure zero. Thus for every c>c_* the ratio μ(I)/h_c(r) tends uniformly to zero. Covering the unit-mass support by arbitrarily small intervals then gives infinite h_c measure.

## Upper gauge on the whole fiber

At residual t every permissible first shifted prime lies within O(t^(−2/3)) of the reciprocal threshold, and Brun–Titchmarsh bounds the number of choices by O(t^(−2/3)/L), as in Euler's proof. After any choice the residual is at most A t^α. A cylinder has diameter bounded by D t^ν, where ν=k−1+4/3 for an order-k read or ν=7/3 for score. Its children are covered by intervals of length D(A t^α)^ν; for small arguments h_c is increasing. Since νs=2, the sum of their h_c budgets divided by the parent's h_c(D t^ν) is

    O(L^(2c log α−1)).

This tends to zero for c<c_*. Iterate from a small starting mass; any finite terminating branches add only countably many points and cost zero. The budgets therefore tend to zero as the maximum covering length shrinks. The same proof includes negative c.

The distinction between a fixed-branching binary subfamily and the full annular inventory is essential: the former has inverse-log gauges, while the latter has a positive ordinary dimension and a squared log–log correction. No assertion about the exact optimizing branches or consecutive-prime blocks follows.

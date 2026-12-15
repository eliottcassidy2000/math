# A fixed shifted-rank mesh attains the adaptive transport order, even in W∞

The [adaptive W₂ mesh theorem](https://github.com/eliottcassidy2000/math/blob/b7b3b4a6ad9e5d91c54942c97ebb6515eaf5ec0c/research/project11-shifted-rank-adaptive-mesh-sharp-w2-order.md) refines a chord until its vertical error is small. For transport recovery the chord law already has a more direct certificate: it is an **endpoint martingale projection** cell by cell. Therefore a uniform *fixed* mesh has the optimal order for **every** W_p, including W∞; adaptivity is not needed for this order, though it may affect constants, vertical error, or exact sparse recovery.

Let n exact interior samples of F(h)=E min(h,X) be available, on a known support interval [a,b] of length R with mean supplied. For 1≤p<∞ the minimax deterministic error (adaptive or fixed) is between R/[4(n+1)] and
```
R/(n+1) · [max_{0≤u≤1} ((1−u)u^p+u(1−u)^p)]^(1/p).
```
The upper bound for p=1 or 2 is R/[2(n+1)]. For W∞ the bounds are R/[2(n+1)] and R/(n+1).

## Fixed construction

For X in a mesh cell [x_i,x_{i+1}] of length l, replace it by x_i with probability 1−u and x_{i+1} with probability u, where u=(X−x_i)/l. This conditional move preserves its mean and preserves every queried min(h,X), because each queried h is a cell boundary and the integrand is affine throughout that cell. The resulting law lives on the mesh. It is determined by the matches at the mesh points: its transform is the chordal interpolant (extend slopes by 1 and 0 outside the support), and the slope jumps give its masses. Thus the procedure needs no hidden access to X; the conditional move is only its proof coupling.

The expected p-th cost conditional on X is exactly l^p[(1−u)u^p+u(1−u)^p]. Point-mass inputs inside a largest cell show this bound for the chord estimator is sharp over inputs and supplied means, as their transport to the two endpoint atoms is forced. The uniform mesh minimizes its largest gap R/(n+1), and the same proof bounds every displacement by that gap, giving W∞. This is a **support** estimate rather than the vertical-error-to-W₂ transfer. In the quadratic case the same conditional cost is the increase in second moment, equivalently twice the area by which the exact curve lies above its chord. The estimator's cost on a particular mesh can therefore be much smaller than its worst-gap bound.

## Deterministic lower bounds from a common transcript

Run any adaptive reader on the uniform law. In each final query gap of length l_i form two alternatives independently: either put that gap's mass l_i/R at its midpoint, or put half at each endpoint. Both preserve the original mass and mean in **every** query gap, so both reproduce all replies in the observed adaptive transcript. Between these two laws, the quantile coupling moves every part of a gap's mass exactly l_i/2 (shared endpoints combine masses without changing that order). Thus
```
W_p^p = sum_i l_i^(p+1)/(2^p R) ≥ [R/(2(n+1))]^p.
```
One output must be at least half this distance from one of the two candidates. This sharpens the constant obtainable by comparing only midpoint collapse with the uniform input, without making a sharp minimax-constant claim.

For W∞, use just a largest unqueried cell, of length l, and keep all other uniform mass fixed. Inside it choose a law with support at the left endpoint and at distance (1−η)l from that endpoint, with mean at the cell midpoint. Its reflection about the midpoint is the second law. Both preserve the cell's mass and mean. At the middle quantile of this cell their positions differ by (1−2η)l: one law has slightly less than half its mass at the left endpoint, while the reflection has slightly more than half at distance ηl. Letting η decrease to zero forces radius at least l/2≥R/[2(n+1)]. Again a common supplied mean is respected (the midpoint mean of the original uniform law). Even arbitrarily small mass in an unqueried gap can matter in W∞.

This argument is for exact widths and a law on a known bounded interval. Under noisy replies the chord slopes may need feasibility repair; this theorem does not identify named cells or recover an arbitrarily small hidden atom split. Archive contrasts: [sparse Wasserstein sharp constants](https://github.com/eliottcassidy2000/math/blob/40f37a70696512cc43404dd9e2acfad753c2cf17/research/project11-sparse-rank-sharp-wasserstein-all-p.md) price approximate vertical data, [restart quantile squares](https://github.com/eliottcassidy2000/math/commit/33b72d4e8561d33c05ef1ccf618064690f0a35d8) use the quantile rather than the raw extremum, and [fractional tail covers](https://github.com/eliottcassidy2000/math/commit/115de613d181ef4e53fb699f9c3c17a2d94caee1) motivate accounting locally before taking a global norm.

# Only ordered starts saturate the heat transport bound

Extend [Euler's sine-weighted contraction](./tournament-fixed-gap-ferrers-exact-wasserstein-contraction.md) in two directions. Fix 0<k<m on a compressed path. At every positive time, equality in the two-start bound occurs **exactly when the initial prefix profiles are pointwise comparable**. Moreover the exact contraction coefficient can be computed for *any* positive cut prices and *any* positive symmetric bond rates. The optimal prices are the unique positive adjoint heat eigenvector, up to scale.

## A time-dependent price rather than a fixed sine guess

Let γ_j>0 be the rate of each orientation across cut j. On differences of prefix profiles, the drift is the Dirichlet operator
```
(Dh)_j = γ_j(h_(j−1)−2h_j+h_(j+1)),   h₀=h_m=0.
```
For any positive price vector w on the cuts put w(t)=exp(tDᵀ)w. Denote by W_w the optimal transport distance for the weighted prefix metric d_w. For ordered starts A≥B, the ordinary common-clock coupling preserves order, hence
```
W_w(P_t A,P_t B) = Σ_j w_j(t)(H_j(A)−H_j(B)).
```
The reverse bound is the 1-Lipschitz linear prefix statistic with coefficients w. For unordered starts, the pointwise meet C=min(H(A),H(B)) is a valid configuration. The same graphical coupling of all three gives
```
W_w(P_t A,P_t B) ≤ Σ_j w_j(t)|H_j(A)−H_j(B)|.
```
These expressions use the heat evolution of the *price*, not just one exponential unless w is an eigenvector.

## Why the unordered inequality is strict

Choose i<j where H_A(i)>H_B(i) and H_B(j)>H_A(j), exchanging A,B if needed. Write q=H_A(j)−H_B(i). Because the counts are nondecreasing with increments at most one and the inequalities are strict, 0<q<j−i. At cut ℓ=j−q, apply the same finite schedule of rightward adjacent sorting moves in the site interval (i,j] to all three starts. Repeated rightward sweeps sort any binary word in that interval, leaving its rightmost sites occupied and the exterior unchanged. The new prefix at ℓ is exactly max(H(i),H(j)−q). It is H_B(i) for C, and strictly larger for both A and B. This gives a strict triangle defect of at least 2w_ℓ for the three evolved profiles at that cut.

For every t>0, the common graphical coupling has positive probability to run precisely this fixed sequence of clock labels before t, with no other rings. On the rest of the outcomes the triangle defect is nonnegative. Taking expectations gives a strict upper bound for the direct A–B coupling. This argument works with unequal positive bond rates and without assuming the two configurations themselves ever coalesce. For ordered initial profiles there is no such defect and the linear witness gives equality.

## Optimal uniform coefficient, with all cuts attainable

For fixed w the exact uniform coefficient at time t is
```
κ_w(t) = max_j [exp(tDᵀ)w]_j / w_j .
```
The upper bound was proved above. For any cut j there are adjacent configurations differing by one legal hop there: put a particle and a vacancy at j,j+1 and distribute the other k−1 particles over the remaining m−2 sites. These two ordered starts have initial prefix difference exactly one at j and zero elsewhere, so they attain the individual ratio. At positive times any uniform maximizing pair must be ordered, with changed cuts supported among the maximizing coordinates.

The matrix exp(tDᵀ) is strictly positive for t>0; D is similar to the symmetric negative definite matrix obtained by placing sqrt(γ) weights on both sides of the standard Dirichlet Laplacian. If −λ is its top eigenvalue and w_* its positive adjoint eigenvector, the minimum of κ_w(t) over positive w is exp(−λt), attained only by multiples of w_*. Indeed multiplying the coordinatewise inequality by a positive left eigenvector gives κ≥exp(−λt); attaining the bound forces equality in every coordinate and hence the positive eigenray. In the unit-rate case w_* is the first sine vector. More generally w_* is the first Dirichlet eigenfunction of D divided coordinatewise by γ. The earlier [spectral-gap proof](./tournament-31-atomic-ferrers-hop-exact-spectral-gap.md) repeats with this eigenweight and gives exactly λ for the symmetric exclusion process as well.

The ordered-versus-unordered distinction uses the actual register, not the outgoing triangle count alone. Across products of independent gaps, sum the costs, use each gap's exact coefficient, and take their maximum; for equality every active changed gap must satisfy its own equality conditions and have the slowest factor. No assumption about compatible moves on other physical clocks is used.

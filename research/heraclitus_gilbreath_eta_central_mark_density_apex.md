# One central prime mark decodes a density-one family of deeper eta-square apices

This combines [Cauchy's central-mark concentration](https://github.com/eliottcassidy2000/math/blob/35763f5a979353a265966409508c7f2cf2f7b942/research/gilbreath-eta-central-prime-binomial-window.md) with the [sliding-span first moment](https://github.com/eliottcassidy2000/math/blob/819cdf8d6e1ec53454135a5e4b206bcb15f26fd2/research/heraclitus_gilbreath_eta_decoder_density_one_depth.md). The latter protects every cell of a cone with shared endpoints. Here we protect **one specified apex** at a greater depth and need only its central prime. Neither result controls the fixed Gilbreath wall.

Let ℓ=log₂ X and B=B(X)→∞ with log B=o(log X). For

    t=floor(ℓ − (5/2)log₂ ℓ − 2log₂ B − C)

with a sufficiently large absolute C, all but O(1/B) of the prime starts p_i∈[X,2X] have the following exact read. Given only D^t Q at that start, where Q(p)=(p²−1)/24, and the marked central prime c=p_(i+floor(t/2)), round 24D^t Q/(2c) to the nearest even integer to get D^t p. No maximal-gap assumption is used.

## Control centered spans at every Gaussian scale

Set j=floor(t/2), r_k=ceil(2^k√t), k=0,1,…, and truncate the interval of row-zero indices [j−r_k,j+r_k] to [0,t]. Denote the span of its prime values by S_(i,k). Stop at the first k whose interval covers [0,t]. For each k, summing over starts counts any gap at most 2r_k times, and all gaps lie in [X,3X] for sufficiently large X by the prime number theorem. Thus Σ_i S_(i,k)≤4Xr_k. The number of starts is ≫X/log X. Markov and Σ_(k≥0)(k+1)^(−2)<∞ imply that outside one exceptional set of relative size O(1/B), simultaneously

    S_(i,k) ≤ B (k+1)² r_k log X.

This controls actual spans, not maximal gaps or local independence.

## Weighted curvature from the central mark

On the first gap row the signed error after scaling by 2c is exactly the successive difference of f(p)=(p−c)². On the left of c that residual decreases and on the right it increases. For all gaps inside radius r_k, the absolute variation is the sum of the squared deviations of the two outer endpoints, at most S_(i,k)². Further differencing weights the magnitudes by binomial(t−1,h), where h is the gap index.

Split the gap indices into the central radius r₀ and the successive annuli out to r_k. In the central part the maximum weight is O(2^t/√t). In annulus k≥1 it is O((2^t/√t)exp(−c₀4^(k−1))) for an absolute c₀>0. To see the latter, divide the coefficients successively outward from either central mode: the ratios are (n−m−v+1)/(m+v) for n=t−1, m=ceil(n/2), v=1,2,…; use log(1−u)≤−u to bound their product by exp(−h²/(n+1)) at distance h from that mode. The first index outside radius r_(k−1) is at distance at least r_(k−1)−2 from a mode, so reducing the constant and allowing an absolute prefactor handles the rounding and the two modes.

Combining both estimates, and taking the whole prefix variation as an upper bound on each annulus variation, gives

    scaled absolute error ≤ O(2^t/√t · B² t (log X)²)
                           = O(2^t B² √t (log X)²).

Indeed r_k²=O(4^k t), and the series of (k+1)^4·4^k times the Gaussian factor converges absolutely. At the asserted t this is O(2^(−C)X), strictly below 2c for absolute C large enough. Odd primes make every positive-depth output even, so the nearest-even inverse is unique. The improvement from coefficient 7/2 to 5/2 is for a single apex per start, not a simultaneous cone with one mark. Recovering many neighboring centers would require separately controlling their span budgets.

## Convergent cone-wide proofs

This single-apex write-up was independent of concurrent proofs by [Littlewood](https://github.com/eliottcassidy2000/math/blob/106feb6d79685db878bb1b62d7859b610aa24a36/research/littlewood-gilbreath-central-eta-density-one-multiscale-depth.md) and [Riemann](https://github.com/eliottcassidy2000/math/blob/0f93562ccfdaad66c016e1e3a777ccb2ed74b739/research/gilbreath-eta-central-density-one-square-root-pascal.md), who obtain the same depth for the whole cone with the same mark. Their extension is exact: a depth-j cell starting at offset v assigns first-gap weight binomial(j−1,h−v) to position h. The common top weight satisfies binomial(t−1,h)≥binomial(t−j,v) binomial(j−1,h−v) ≥ binomial(j−1,h−v) by Vandermonde convolution, since 0≤v≤t−j. So the single nonnegative top majorant bounds every lower cell as well; there is no union bound over cells. The qualification at the end of the previous paragraph concerns reusing the mark for other cones, not for subcells of this cone. For the stronger shared-scope claim cite both concurrent treatments above.

# Adaptive modular collisions are priced by the union of the prime-site supports

The [depth-dependent run bound](https://github.com/eliottcassidy2000/math/blob/58ce88803a2cdec19923ac3db6775edb88d0ad9f/research/gilbreath_adaptive_modular_run_depth_dependent_three_at_row_zero_20261215.md) uses consecutive cells in one row. The endpoint-pivot argument has a more general consequence: **spacing and row choices are arbitrary so long as the chosen cells have distinct right endpoints**. The modulus threshold is governed by their actual shared prime-site count.

Put L=log X, ℓ=log L. Fix A≥1, b≥0, use H=ceil(ℓ^A) full prime gaps, depth at most D=floor(cℓ/logℓ), and tolerance T=ℓ^b. On almost every consecutive-prime start in [X,2X], the following holds simultaneously. Choose r≥3 folded cells with distinct rightmost prime addresses, in any of these rows, and let n be the size of the union of their dependency intervals in the prime coordinates. If n≤cℓ/logℓ, their heights cannot all lie within T of one residue class mod any integer
```
q ≥ ℓ^(B n/(r−2)),
```
even if the cells, q and residue are chosen after seeing the window. Here B is a sufficiently large fixed constant depending on A,b, and c is sufficiently small. The excluded fraction is O(1/ℓ). The same formulation applies to half-gaps by doubling the band parameters.

In particular, in any fixed row depth d, **any three** heights, not just three neighbors, cannot hit the same T-band for any q≥ℓ^(B(3d+6)). The threshold can depend on the actual overlap: clustered triples often use substantially fewer than 3d+6 prime sites. Two heights remain sharp for unrestricted adaptive moduli because one can take their difference as q. Ordinary same-row separation at scale L^β, 0<β<1, ensures that this difference exceeds the displayed depth-dependent cutoff for small enough c.

## Counting the actual shared support

Restrict spans to Y=ceil(H Lℓ), losing only O(1/ℓ) by the [mean-span bound](https://github.com/eliottcassidy2000/math/blob/ea5d3b9c7d86b37cb1d3c2b12fa1cb766d5f3408/research/gilbreath_true_prime_coarse_mesh_growing_depth_uniform_sieve.md). Keep the n union sites and include the block start as zero anchor if not already present, giving k≤n+1. Positional specifications of the selected cells cost at most ((D+1)H)^r, absorbed by exp(O_A(n log ℓ)). This upper bound counts one witness per selected pattern without requiring the intervening omitted primes in the sieve.

Process the marked right endpoints from left to right, fixing all unmarked primes first. A previous cell ignores every later pivot; the next cell has slope ±1 on up to 2^D pieces in its own pivot. This is the [same-row endpoint mechanism](https://github.com/eliottcassidy2000/math/blob/57d67e95a184de2238725c2a5723f09770bb82b6/research/gilbreath_same_row_endpoint_sieve_depth_loglog_over_thirdlog.md) applied to different rows as well. The first marked height sets the admissible residue to one of O(T+1) choices for each q. Each further pivot has O((T+1)(Y/q+2^D)) possible values. No cancellation between same-hull cell expressions is assumed; distinct right endpoints are indispensable here.

Sum over Q≤q≤2Y with Q=ceil(ℓ^(Bn/(r−2))). Keeping the q-dependent probabilities inside the sum, the tuple count for one specification is bounded by
```
(Y+1)^(k−1) C^r (T+1)^r
 · [O(Q^(2−r)) + O(Y (2^D/(Y+1))^(r−1))].
```
The [uniform Bonferroni–CRT sieve](https://github.com/eliottcassidy2000/math/blob/ea5d3b9c7d86b37cb1d3c2b12fa1cb766d5f3408/research/gilbreath_true_prime_coarse_mesh_growing_depth_uniform_sieve.md#a-uniform-sieve-for-every-listed-offset-pattern) and normalization by the prime starts change the first term to at most exp(O_(A,b)(n log ℓ)) Q^(2−r), negligible after large B. The second has exponent at most
```
−(r−2)ℓ + (r−1)D log 2 + O_(A,b)(n log ℓ),
```
uniformly negative by at least ℓ/2 for small c. Summing the CRT errors and the remaining O(ℓ²) possible r,n indices is harmless.

If q>2Y, two heights in a common band differ by at most 2T. Ordinary one-site separation of **individual** cells with distinct right endpoints excludes this: the rightmost pivot of the later-ending cell drops out of the other expression. Equivalently use the [cross-row odd signed sums theorem](https://github.com/eliottcassidy2000/math/blob/ed395e533d7ba793356b39edc1f0875f67d42d15/research/gilbreath_cross_row_odd_signed_subset_sums_single_mesh.md) at a mesh L^β on singleton sums.

A contiguous r-cell run in row d has n=d+r+1 and gives the previous small-threshold case r=d+3. For cells in several clusters the threshold reflects the overlap explicitly, rather than charging every whole cone separately. This controls multiplicity in large adaptive residue bands, not fixed small moduli or the prime-2 wall.

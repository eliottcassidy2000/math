# Count starts, not overlapping windows: exact lattice law for the longest streak

The [growing-streak threshold](./hadamard_perron_growing_extreme_streak_cycle_mean_20261212.md) can be made local. Keep its exact endpoint, traffic and read-histogram conditioning, with positive compact-interior densities. Write d for the row totals of the traffic, P for its conditional transition matrix, a_i for the per-slot long probabilities and Q=P diag(a). For a streak targeted at length ℓ=O(log N), set
```
Λ_ℓ = dᵀ diag(1−a) Q^ℓ 1.
```
If Λ_ℓ tends to a finite λ, the number of streaks of at least ℓ beginning just after a short run converges to Poisson(λ). Consequently the maximum M satisfies
```
Pr(M<ℓ) = exp(−Λ_ℓ) + o(1)
```
on bounded-intensity windows. This formula uses the **actual matrix power**, so it keeps periodic factors on bipartite or other periodic quotients.

## The exclusion removes clumping

A marked start is a short run followed by ℓ long runs. Any two such starting positions closer than ℓ+1 are incompatible: the short run for the second would lie inside the first long block. Thus every contributing factorial-moment term consists of disjoint marked words. Contract each word to its separately distinguished dummy arc in the exact Euler-trail count. The uniform O(log² N/N) ratio of the transition factors gives the usual Markov product with initial rate d_i, for any fixed number of marks. The conditioned-length factors are independent to relative o(1) by the same unread-sum local limit: impose all monitored long lengths, and include short slots by inclusion–exclusion (there are finitely many of them and their probabilities are bounded below). This yields the factorial moments Λ_ℓ^k(1+o(1)). The word sum is precisely the matrix power in Λ_ℓ; no spectral approximation and no omission of the preceding short run is needed.

There is one extra possible start at the first run, which has no predecessor. Its probability is O(Λ_ℓ/N): for its initial class choose any legal predecessor in the fixed strongly connected quotient. That predecessor's traffic is order N, its transition probability into the initial class is bounded below, and its short probability is bounded below. Its term in Λ_ℓ dominates N times the boundary-start weight, up to a fixed constant. The same slot and word estimates hold at endpoints by the fixed-profile count. Thus this exception changes the limit by o(1).

For a growing b, Q1≤a_max·1 with a_max→0. It follows Λ_(ℓ+1)≤a_max Λ_ℓ and Λ_(ℓ−1)≥Λ_ℓ/a_max. Along any subsequence with Λ_ℓ→λ∈(0,∞), the maximum therefore lies on just ℓ−1 and ℓ with limiting probabilities exp(−λ) and 1−exp(−λ). Vanishing intensities use the first moment, and diverging intensities use the disjoint second moment (or the window result for streaks). For a fixed b the full survival formula on bounded-intensity integer windows is the corresponding lattice extreme law.

The key extra mark is the **one short run preceding the streak**. Without it, several overlapping windows share the same rare event, and a naive Poisson count reads the wrong multiplicity.

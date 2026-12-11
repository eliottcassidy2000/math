# A cheap node readout that the complete rank histogram misses

The [quenched tiling theorem](hardy_unmarked_full_rank_histogram_self_averaging_20261211.md) makes the entire completion-rank histogram asymptotically uninformative about a uniform unmarked node at fixed parity. Here is an explicit contrasting readout: the directed triangle count, or equivalently the sum of squared score imbalances. It is invariant under changing the spine or reversing all arcs; it is computable in quadratic time from either chart.

For a tournament T of order N let C₃(T) count cyclic unordered triples, H(T) count oriented Hamilton paths, μ=N!/2^(N−1), and D_v=2 outdeg(v)−N+1. For uniform labeled T,
```
H/μ − 1 = Q + R,
Q = 1 − Σ_v D_v²/[N(N−1)]
  = 8(C₃−binom(N,3)/4)/[N(N−1)],
E R² = O(N^−2).
```
Here Q is the exact degree-two Fourier projection. In particular √N (H/μ−1) and √N Q converge to the same N(0,2) law. These fluctuation statements transfer to uniform unmarked nodes in distribution by the exponential TV bound, and remain true after merging converse. See [Janson's random-tournament Hamilton cycle theorem](https://onlinelibrary.wiley.com/doi/10.1002/rsa.3240060209) for a related result; this note uses the path/tiling normalization and does not claim priority for a tournament CLT.

## Projection and score identity

Write x_vw=+1 when v→w, −1 otherwise, with x_vw=−x_wv. Expand H/μ as in the [spine variance computation](hardy_unmarked_tiling_rank_histogram_transfer_20261210.md). A linear term cancels by reversing its block; a pair of disjoint path edges likewise cancels by reversing one block. Two edges incident at v occur together only as one coherent wedge. There are 2(N−2)! orders containing the undirected wedge, and in either orientation the coefficient of x_va x_vb is negative. Thus its coefficient is −2/[N(N−1)], giving Q by expanding D_v². The cited common-run variance formula shows that degrees above two together contribute O(N^−2) in squared norm. The triangle formula follows by subtracting the transitive triples, counted once at their source by Σ_v binom(outdeg(v),2). Reversal leaves C₃, Q and H unchanged.

## A direct fluctuation check

Represent the independent edge signs by one variable per unordered edge. Normalize Q by √N. The coefficient of each product is O(N^−3/2), and any edge appears in O(N) products. Replace edge variables one at a time by independent standard Gaussians. With all others fixed, the normalized polynomial has form U+xV, where V is a linear form with squared coefficient sum O(N^−2). Under any mixture of signs and Gaussians its fourth moment is O(N^−4), so E|V|³=O(N^−3). Taylor expansion of the characteristic function through order two gives a total replacement error O(N^−1) at each fixed frequency. The constant and the first two moments match.

In the Gaussian model, let G be the edge vector and M the oriented incidence of the complete undirected graph. MMᵀ=NI−J, so ||MG||²/N is chi-square with N−1 degrees of freedom. The Gaussian **multilinear** polynomial equals (2||G||²−||MG||²)/[N(N−1)]. Its first term can be centered away at scale √N: Var(2||G||²)=O(N²). The chi-square CLT gives N(0,2) for the normalized polynomial. The Fourier remainder is negligible at that scale.

## What the histogram loses

At either parity, take the one-bit threshold 1_(Q>0). Its entropy tends to one bit. By data processing, the full random-spine rank histogram carries o(1) bits about that threshold. The same is true for any fixed number of quantile bins of Q; in fact the expected conditional-TV result gives asymptotic independence of the profile from the **entire** readout, without binning. Thus this is not a lack of node variation: it is a measurable loss of a concrete signal that is directly available in the binary chart. A next target is a low-cost *joint* statistic of two sampled spines that reconstructs a nonzero fraction of this triangle fluctuation, without reading the rest of either chart.

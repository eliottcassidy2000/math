# Rare hubs need not break the shared-read Poisson law

The [physical-pair availability theorem](https://github.com/eliottcassidy2000/math/blob/a6d3469dd251ed77655103656c6072f051e61e77/research/gilbreath-overlapping-selector-availability-poisson-and-hubs.md) bounds the maximum degree by o(√N). It suffices instead that **for every fixed ε>0, the number of distinct pair edges incident to vertices of degree greater than ε√N is o(N)**. Thus some hubs can be much larger than √N. What matters is whether they own a nonvanishing fraction of the distinct pair edges.

Keep the original assumptions: O(N) individually rebuildable selector sides, N distinct physical optional intervals, a uniform missing set of size r with r/√N→λ, and |E|/N→c. Long suffix obstructions cost o(1) by the original union bound. For pair obstructions, if H and G differ by e edges, couple on the same missing set. The difference in the probabilities of missing no pair is at most

    e r(r−1)/(N(N−1)).

Indeed both events can differ only if one of the changed edges has both ends missing. The same bound controls the total variation of the complete missing-pair count distributions.

By the assumed tail condition one can choose ε_N→0 slowly enough that deleting all edges incident to degrees above ε_N√N removes o(N) edges. The remaining graph has maximum degree o(√N) and the same limiting edge density. Apply the earlier factorial-moment theorem there, then transfer by the bound above. The count still tends to Poisson(c λ²) and the rebuild probability to exp(−c λ²).

An easy sufficient test is Σ_v deg(v)²=o(N^(3/2)), since the edge mass above ε√N is bounded by Σ_v deg(v)²/(ε√N). It is not necessary: take the path and add a hub joined to ⌊N^(4/5)⌋ vertices. Deleting its added edges changes survival by O(N^(−1/5)), yet the maximum degree is order N^(4/5) and its squared degree alone exceeds N^(3/2). Conversely the critical disjoint-star example has order N pair edges attached to the √N-degree centers, so the trimming condition correctly rejects it. This is a statement about shared optional reads, not the distribution of true prime gaps.

# Completion deck in the named-score angle window

Use the uniform labelled tournament model of the [score-assisted critical-window theorem](https://github.com/eliottcassidy2000/each-problem/commit/983ef570188e4a88c42d70e7124197cdb9046c2a). Keep each named incident-edge signed angle independently with probability p=(log n+c)/(2n−4), and observe all named scores. Set ρ=e^(−c)/2 and let D be the number of labelled tournaments consistent with the observations.

For ρ<1 the **whole completion deck** is, with probability tending to one, a Boolean cube of independent reversals of pairwise vertex-disjoint hidden directed cycles. In particular
```
D ⇒ 2^Z,      Z ~ Poisson(μ),      μ=−log(1−ρ)−ρ−ρ²/2.
```
The optimal average probability of guessing the board tends to exp(−μ/2)=sqrt((1−ρ)exp(ρ+ρ²/2)), rather than the unique-reconstruction probability exp(−μ). For ρ≥1, D tends to infinity in probability and the optimal guessing probability tends to zero. These refer to a uniform prior on labelled boards, not a priori regular scores or noisy angles.

## Proof

The cited theorem's observation estimates give a score-witness pinning the giant sign with probability tending to one. In the subcritical regime they also exclude all directed cycles using paired observation variables and all hidden simple paths beyond C log n. Directed isolate-cycle counts in every fixed finite set of lengths converge to independent Poissons of means ρ^k/k. For fixed length cutoff J, their vertex-overlap expectation tends to zero by the same fixed-subgraph estimate: overlapping distinct cycles have more edges than vertices in their union, and opposite orientations of the identical edge set cannot both occur. The geometric tail bound from the theorem then lets J tend to infinity, giving both disjointness with high probability and the finite Poisson total.

Score preservation is exact conservation: the flipped arcs form a directed Eulerian subgraph of the original orientations. Any such subgraph decomposes into directed simple cycles by successively taking a closed trail and splitting on repeated vertices. On the high-probability event, each cycle in any decomposition is an isolate cycle, and the available isolate cycles are disjoint. Each subset of these cycles flips independently, changes no observed angle, and preserves every named score. This proves the deck assertion without assuming that the observation variables were independent.

For ρ≥1, fix J first. All directed isolate cycles of lengths 3 through J are disjoint with high probability and may be flipped independently, regardless of whether longer cycles or the large component are understood. The finite Poisson mean Σ_{k=3}^J ρ^k/k tends to infinity with J. For each prescribed deck size, take the n-limit with J fixed and then enlarge J; D tends to infinity in probability.

Finally the mask of kept angles is independent of the original uniformly sampled board. Every named orientation in a fixed consistent deck has the same posterior probability 1/D; equal scores are hard constraints, not extra sampling weights. Thus conditional MAP success is 1/D. Bounded convergence in law yields E[2^(−Z)]=exp(−μ/2) below threshold, and convergence to zero otherwise. This argument does not imply convergence of the mean posterior entropy or the mean deck size: those need their own tail bounds.

Archive lenses: [weighted circulation](https://github.com/eliottcassidy2000/each-problem/commit/cf94fb2a837ecea4d44e538e358fd511e785ed49) retains the actual flipped cycles instead of only a vertex count; [the shallow deadline law](https://github.com/eliottcassidy2000/abstract-structures/commit/4564f92969f7cfa2392b7c874a1f1b261bea381b) illustrates why different sampling rules need not give the same probability; [marked determinant decks](https://github.com/eliottcassidy2000/each-problem/commit/87e1d76d63184ec569f3fb64df562c1f679b9151) retain literal disjointness before aggregating. None changes the model assumptions here.

# The signed Collatz cap matching has a log–log Hamilton law

Keep exactly the marked matching in the [outer-chord signed Collatz construction](./gauss-outer-chord-collatz-two-rail-matching-and-hamilton-compiler.md), on vertices 0,...,R: a selected mark x→y comes from 2^h y=3x±1 with x,y odd, h≥3, x+y>R, and x²+y²≤R². All other arcs go in increasing order. Let H(R) count its directed Hamilton paths. Then, with natural logarithms,

    log H(R) = R log R − R log log R + O(R).

This counts the full marked matching, not the full circle cap tournament or a freely chosen matching. The first two terms follow without factorial-size enumeration. The reason is that paths use only order R/log R backward steps to achieve this scale; using every available mark is not required. The lower bound must exclude illegal forward uses of omitted marked arcs, not just count the available gaps.

## Upper bound: number of used backward blocks

Let n=R+1, m=number of marks. Any path uses some k≤m backward arcs. There are at most (m)_k ordered choices of those distinct disjoint two-vertex blocks. All remaining vertices must fall into the k+1 forward runs, and a choice of run determines their order inside it, so an upper bound is

    H(R) ≤ Σ_(k=0)^m (m)_k (k+1)^(n−2k).

For k<=n/log n the logarithm of a summand is at most n(log n−log log n)+O(n) directly. For larger k write z=(k+1)log n/n. Since m≤n and log(k+1)≥log n−log log n, the logarithm is at most

    n(log n−log log n + log z) − (k/2) log n,

for large n. Here log z−z/2 is bounded above, so the same estimate holds. The O(n) summands cost only O(log n) extra in the logarithm. This upper bound applies to arbitrary backward matchings in an ordered tournament, independent of Collatz.

## Lower bound: two disjoint gap palettes

Every source in the signed cap lies above every target. The full marked matching therefore splits its endpoints into a low shore of targets and a high shore of sources, with potentially neutral vertices in both. Choose floor(m_h/log R) backward blocks from each exponent h, where m_h is the number of named marks in that layer. Arrange the chosen blocks in order of h, making each layer a consecutive batch; within a layer use any fixed order. The total number K is O(R/log R), since m≤n. Make K odd, if necessary removing one block from an occupied layer. For large R there are many selected blocks already at h=3. Any neighboring chosen blocks can be connected forward because the previous block ends in the low shore and the next starts in the high shore.

Number the K+1 gaps from 0 to K, in this fixed sequence of blocks. An unused low endpoint may use only even gaps, and an unused high endpoint only odd gaps. A neutral vertex may use either. This assignment **prevents every forbidden forward marked adjacency** among the free vertices: its two endpoints lie in opposite palettes and cannot fall into the same increasing run. A marked pair involving a used block is already consumed as an entire backward block and so cannot make another illegal adjacency. All other run-to-block and block-to-block connections are forward by the numeric gap condition.

Let v have distance at least R^(3/4) from both ends of [0,R], and put δ=min(v/R,1−v/R). Choose h≥3 with α=3/2^h between δ/8 and δ/4. Every mark in this layer has target <v and source >v. Indeed y≤αR+1/2^h and x>R−y. Also its cap interval in x has length at least c R α for an absolute c>0: subtract R/(1+α) from R/√(1+α²) and allow O(1) shifts caused by the sign. Each exact halving rail is one residue class mod 2^(h+1); even one rail therefore gives m_h≫Rα², since Rα²≫√R in the current range. The consecutive batch of selected h-blocks contains ≫Rδ²/log R internal gaps, at least that many up to a constant even after restricting to either parity. They all accept v, because neighboring used endpoints bracket v. Removing one block to arrange odd K does not affect this estimate.

Every free vertex smaller than R^(3/4) can use the first even gap: it is below all selected sources and cannot be an omitted high endpoint. Similarly a free vertex larger than R−R^(3/4) can use the last odd gap. Therefore each of the other free vertices has ≫Rδ²/log R choices independently. Sorting its own run gives a unique valid path. Sum the logarithms of the numbers of choices. There are n−O(R/log R)−O(R^(3/4)) interior free vertices; the omitted factors would cost only O(R). Also Σ_(1≤v<R) |log(min(v/R,1−v/R))|=O(R) by the elementary factorial integral estimate. Consequently

    log H(R) ≥ R(log R−log log R)−O(R),

which closes the two-term law.

The [full Gauss cap factorial mechanism](./outer-chord-full-cap-small-spectrum-and-factorial-growth.md) uses genuine directed triangles of a different graph. The [neutral-staircase gap expansion](./chord-matching-neutral-staircase-hamilton-growth.md) keeps the matching endpoints named; the two-gap-palette argument here is what permits omitting most marked blocks without restoring their deleted forward edges. The [chord’s equal-area exchange](./chord-arc-chan-pak-two-cell-exchange-consecutive-odd-pairs.md) concerns exact small variation, whereas the present theorem concerns the growth of one fixed signed-matching family. It neither fills Chan–Pak gaps nor implies genuine Collatz convergence.

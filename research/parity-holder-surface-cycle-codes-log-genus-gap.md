# The worst graphic exponent gap grows logarithmically in orientable genus

[The planar two-face charge](https://github.com/eliottcassidy2000/abstract-structures/blob/6ee4b19b898d786e710a3b26203ea87263741912/research/parity-holder-planar-cycle-codes-sharp-exponent-ratio.md) gives the exact planar ratio 2r/(r+1) at cycle rank r. With handles, the sharp **order of growth in genus is logarithmic**, not linear in the missing facial constraints or in the nullity.

Let R(g) be the supremum of d/beta for binary cycle codes realized by finite positive-weight graphs of orientable genus at most g, where d is the least nonzero cycle-word cost and beta is least support cost per dimension over nonzero subcodes. Then

    R(g) = Θ(log(g+2)),
    R(g) ≤ (2/3) log₂(g+2) + O(log log(g+3)).

The upper bound uses a weighted Moore path argument after an exact cubic expansion, combined with Euler charge on high-rank shortenings. The lower bound uses ordinary simple unit-weight graphs. No claim of a sharp leading constant is made.

## Localize the shortening, then count surviving face boundaries

Shorten to an actual edge set, then remove bridges and isolated vertices. The remaining connected components have positive ranks, and cost/rank of their union is a rank-weighted average. It suffices to bound d j/A on each such component, where j is its rank and A its total cost. Its own minimum is at least d. Cap off the boundary of its orientable regular neighborhood to get a cellular embedding of genus g'≤g. This ambient-genus inequality follows, for instance, by taking the disjoint handle curves of the neighborhood; their intersection form still has rank 2g' on the surrounding surface.

Euler gives f=j+1−2g' faces. If f≥2, each face boundary, taken mod two, is a nonzero even subgraph: the face adjacency dual is connected, so every face has an edge with a different face on the other side. The total of these binary boundary costs is at most 2A. Thus when j>4g, the ratio is at most 2j/(j+1−2g)≤4. The planar proof gives the stronger rank dependence when g=0. Nothing has been assumed about a one-face embedding at small rank.

## Why the genuinely cubic core has the right cost

For a connected component of rank j≥2, first suppress paths through degree-two vertices, replacing them by edges of their summed costs. Then split any vertex of degree k>3 into a tree of k−2 vertices, attach its original darts at the available ports, and give internal tree edges cost zero. This produces a cubic multigraph on n=2(j−1) vertices and m=3(j−1) edges. Neither operation changes the total cost or the shortest cycle cost. For the second, any old simple cycle lifts along its unique tree paths; a new cycle contracts to a closed walk containing an old cycle, since the zero-cost edges alone form a forest. This passage from degree two to degree three is an exact transport of the weighted shortest-cycle problem. Zero costs are temporary in the proof only.

The following weighted version of the [Moore counting method](https://web.math.princeton.edu/~nalon/PDFS/ahl1.pdf) needs only a direct stationary walk. Start uniformly on a directed edge and take a k-edge nonbacktracking walk, choosing between the two available forward darts at each step. Uniformity on directed edges is stationary, because each target dart has exactly two allowed incoming darts. Expected weight is kA/m; at least epsilon/(1+epsilon) of walks have weight at most (1+epsilon)kA/m. Each individual walk has probability 1/(m·2^k). If

    m·2^k epsilon/(1+epsilon) > n²,

two such walks share their ordered endpoints. If the shortest cycle cost exceeded 2(1+epsilon)kA/m, each short walk would be simple, and two distinct such paths with the same endpoints would enclose a cycle of cost at most that threshold, contradiction. A nonsimple nonbacktracking walk itself contains a cycle, so it cannot evade the argument. Loops and parallel edges are handled by oriented darts.

Take epsilon=1/log₂(j+2) and k=ceil(log₂(4j(1+epsilon)/epsilon))+1. Then d j/A≤2(1+epsilon)k j/[3(j−1)], which is (2/3)log₂(j+2)+O(log log(j+3)). Rank one has ratio at most one. Combine this with the face charge for j>4g to get the genus upper bound.

## Simple high-girth graphs give the lower order

For large n draw G(n,4/n). The edge count lies between 7n/4 and 9n/4 with probability tending to one. The expected number of cycles of length at most floor(log₄(n)/2) is O(sqrt n), by the elementary bound 4^l/(2l) for length l. Hence some graph has the stated edge bounds and at most n/4 such cycles. Delete one edge from each listed short cycle. There are then still at least 3n/2 edges, cycle rank at least n/2, and least cycle weight Ω(log n). With unit weights the full support gives beta≤m/j, so d/beta≥d j/m=Ω(log n). A graph with m edges embeds in orientable genus at most m, for example by adding an individual handle when an edge must bypass the previously drawn graph. Taking n=floor(g/4) gives the asserted lower bound with a simple graph. Bridges and repeated generator coordinates may subsequently be discarded or merged with their weights; the cycle measurements are unchanged.

## Archive bridges

- [Triangle-to-Petersen cycle tariffs](https://github.com/eliottcassidy2000/math/blob/dab347d8c99b02aaeb8ad229b0b0a1906f593672/research/moore-triangle-petersen-odd-cycle-fault-reading-tariff.md) compare a cycle length as a genuine read budget. Here the cost-preserving cubic core turns the same degree change into a weighted nonbacktracking count, not an implication about which Moore graphs exist.
- [The chair-marked cusp splice](https://github.com/eliottcassidy2000/math/blob/dab347d8c99b02aaeb8ad229b0b0a1906f593672/05-knowledge/results/chair_marked_cusp_splice_20261205/README.md) retains peripheral data through a compact cap. Capping the graph neighborhood similarly preserves the relevant local boundary cycles, but not all homology.
- [The 27-site Pythagorean/Moore transport](https://github.com/eliottcassidy2000/math/blob/dab347d8c99b02aaeb8ad229b0b0a1906f593672/05-knowledge/results/pythagorean_27_recurrence_crossover_brouwer_moore_transport_20261209.md) distinguishes drawing dimension from a genuine change of the marked incidence structure. Genus in this result belongs to the physical graph code, not to a suggestive drawing of a different carrier.

These bounds concern the geometric behavior of one random-sign certificate; they do not estimate fixed Liouville or prove a prime-gap theorem.

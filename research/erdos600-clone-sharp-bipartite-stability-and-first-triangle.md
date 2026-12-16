# Erdős #600 clone model: exact bipartite stability and the first triangle

In the [connected sharpness and stability note](https://github.com/eliottcassidy2000/abstract-structures/blob/d47ff2d0b20784f81d2c9f1b3b15cab32f7bfcfd/abstract-concepts/erdos600-sharp-regular-multiple-clone-retirement-barrier.md), let k≥7, let S and W be the k duplicated and k retired sites in a regular one-page graph, and write δ for the shortfall from the sharp gain bound. Put m=floor(k/2) and M=floor(k²/4).

**If δ<m−2, both marked subgraphs are already bipartite.** Only edge additions are needed to complete them to complete bipartite graphs, at most δ in total (rather than 3δ edits). The cutoff is sharp: at δ=m−2 a duplicate set can contain a triangle even on a connected regular host. The first triangle also has a short exact structural description.

## Odd-cycle barrier

A k-vertex triangle-free graph that is not bipartite has a shortest odd cycle of length ℓ≥5. It has no chord (a chord gives a shorter odd cycle). Any outside vertex has at most two neighbors on this cycle: three or more neighbors would create at least three circular gaps, each ≥2 since there are no triangles. An odd gap exists and is at most ℓ−4; along with the two outside edges it creates a shorter odd cycle. So deleting the cycle removes at most ℓ+2(k−ℓ)=2k−ℓ edges. Mantel on the remainder gives

    e ≤ 2k−ℓ + floor((k−ℓ)²/4) ≤ 2k−5+floor((k−5)²/4) = M−(m−1).

This is strictly below the possible edge count in the near-sharp range. In fact in the exact clone ledger
`δ = [M−e(S)] + 3[M−e(W)+T(W)] + J`,
where J charges each base triangle meeting both sets at least two. All three summands are nonnegative. If a marked set has a triangle, the existing triangle deletion bound gives e≤k+floor((k−3)²/4)=M−(m−2), so δ<m−2 implies triangle-free for both. The odd-cycle bound then implies bipartite for both.

In any bipartition on a marked set of e edges, completing it takes precisely ab−e≤M−e additions, with a+b=k. In particular if its parts are a,b, then (a−k/2)²≤M−e+1/4. If q denotes the number of mixed old triangles, this proves the joint bound
`add(S)+3 add(W)+2q≤δ`.
It only describes the marked subgraphs; adding those edges in the host is not claimed to preserve the one-page condition.

## Sharp onset and its shape

At δ=m−2, if S contains a triangle, deleting it must saturate both bounds: all k−3 outside vertices have exactly one neighbor on that triangle and the outside subgraph is a balanced complete bipartite graph. There are no mixed old triangles and W is balanced complete bipartite. For each of the three triangle vertices, its attachment type may occur wholly on one outside shore or exactly once on each shore; the latter creates one additional internal triangle. It cannot occur more than once on either shore if both shores use it, because an attachment edge would then lie in more than one triangle. Conversely this attachment condition gives an at-most-one-page marked graph, since these are its only possible extra triangles. At the same δ the retired set cannot contain a triangle (its ledger coefficient is three), and cannot have any odd cycle by the prior bound.

For a sharp connected example, take a triangle with a balanced complete bipartite graph on k−3 outside vertices. Attach one entire shore to the first triangle vertex and the other shore to the second. For W take a disjoint balanced complete bipartite graph on k sites. Give each as-yet-unpaged edge a private tip; neither marked set changes. Join the two components by one new triangle on one private tip per component and one new vertex. This creates no mixed marked triangle and preserves one page on every edge. All triangle-degrees are at most ceil(k/2), and a private tip of degree one remains. Now apply the [connected ternary-coordinate regularization](https://github.com/eliottcassidy2000/abstract-structures/blob/d47ff2d0b20784f81d2c9f1b3b15cab32f7bfcfd/abstract-concepts/erdos600-sharp-regular-multiple-clone-retirement-barrier.md) to any target r≥ceil(k/2). In a common copy address, the marked sets still have e(S)=M−(m−2), e(W)=M, and no mixed triangles. The exact ledger gives δ=m−2. The boundary therefore cannot be improved to require both marked sets bipartite.

The [first cut-budget proof](https://github.com/eliottcassidy2000/math/blob/a9cffcb15f71e83913e52ad2b9e06db0eabb34e5/research/petersen-seven-adaptive-distinct-cuts-hamming-obstruction.md) is a separate example where the first odd cycle forbids complementing a cut. The [one-prime nesting obstruction](https://github.com/eliottcassidy2000/math/blob/d173cd1452fb73b2ffaa8b5a9f2819cadeaa8fe8/research/gilbreath-shift-fifteen-one-prime-lookahead-nesting-frontier.md) similarly isolates the first failure and constructs a matching boundary example. The [distinct-owner repair](https://github.com/eliottcassidy2000/math/blob/main/research/erdos600_legal_nonedge_matching_mutual_conflict_paths_cycles_20261214.md) changes a different variable (host edge support), and this clone bound does not imply a bound for that model or solve Erdős #600.

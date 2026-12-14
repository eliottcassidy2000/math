# Same-order page additions on every edge outside a small reservoir

**Theorem (actual graphs).** Let G be an n-vertex graph in which each edge is in exactly one triangle, maximum degree Δ≥2, and e edges. Fix an integer ℓ≥1. Put a=(4ℓ+2)Δ²−(2ℓ+5)Δ+1. If n≥a+2, then on the same vertices we can obtain a graph with each edge in between 1 and ℓ+1 triangles and add at least
```
2ℓ ceil(e (n−a)(n−a−1)/(n(n−1)))
```
edges, using only insertions. In fact there is a set A of a centers such that every old edge outside A gets exactly ℓ new pages, all other old edges keep their original page, and every inserted edge has one page. Thus for fixed ℓ and Δ=o(√n), the final edge count is at least (1+2ℓ−o(1))e.

This strengthens the [remote matching repair](https://github.com/eliottcassidy2000/math/blob/2428948b41c13bf572a1641b7934eda7756ce418/research/erdos600_remote_triangle_matching_batched_same_order_gain_20261214.md). The archived [marked endpoints](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/extension-ledger-and-arithmetic-guard-separators.md) and its [knight-anchor source](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/05-knowledge/results/nim39_fraction_dynamics_20261210/KNIGHT.md) suggest retaining two distinct constraints: one center's endpoints must avoid old clashes, and two centers sharing an endpoint must avoid their own old clash. The second rule replaces the matching restriction without requiring A to be independent.

## Two conflicts, not one

By averaging, choose |A|=a so at least the stated fraction of all e edges have both endpoints in B=V\A. For each edge xy of G[B], take ℓ named copies and assign each copy a center v∈A. Insert vx and vy. Require:

1. Its center is outside both original closed two-balls of x and y.
2. A center serves edges forming an induced matching in G[B]. Copies of the same edge are distinct at this step, so they must receive distinct centers.
3. For any two copies whose edges share an endpoint, their centers are not adjacent in the old G[A].

The triangle verification is exhaustive. A triangle with exactly one new edge would be an old two-hop path between its endpoints, excluded by rule 1. No triangle uses three new edges, since all new edges go between A and B. With exactly two new edges the third old edge is either in B or in A. In B the two spokes have one common center; rule 2 forces the two endpoints to belong to its one intended page. In A the two spokes have one common endpoint in B; rule 3 forbids the third edge. Distinct copies never repeat a spoke by rule 2. This proves the required exact page counts.

## Lists with enough room to overlap at endpoints

Assign copies greedily. For xy write w=d(x)+d(y)≤2Δ. The matched-link two-ball calculation from the remote matching theorem excludes at most 1+w(Δ−2) centers in A. The old closed-neighborhood union of x,y has exactly w−1 vertices, since their only common closed neighbors are x,y and their one page vertex. To meet rule 2, forbid the centers of previously assigned copies whose edge meets this union, at most ℓ(w−1)Δ−1 (subtract the current copy, which is in the count). To meet rule 3, forbid the old neighbors in A of the already used colors on copies meeting x or y. There are at most ℓ(w−1)−1 such previous copies; each forbids at most Δ centers. The total number forbidden is at most
```
1+w(Δ−2) + ℓ(w−1)Δ−1 + [ℓ(w−1)−1]Δ
  ≤ (4ℓ+2)Δ²−(2ℓ+5)Δ = a−1.
```
Hence a legal center always remains. This proves the theorem with overlapping repaired edges, including the cap-two case ℓ=1 with a=6Δ²−7Δ+1.

## Where the theorem cannot be used

The small-degree condition is meaningful for sparse starting graphs, but **cannot hold for large cap-one extremizers**. The all-order [Ruzsa–Szemerédi lower bound](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Combinatorics/Extremal/RuzsaSzemeredi.html), using Behrend in the ordinary three-part progression construction, gives e(G)≥n² exp(−O(√log n)) for such extremizers. Therefore their maximum degree is at least 2e(G)/n=n^(1−o(1)), eventually far above √n. This applies equally to the earlier remote-matching conditional statement. A remaining route must use actual permissible-center lists on dense hosts, or another repair altogether, not just bound them by Δ². This is not a proof of Erdős #600.

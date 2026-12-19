# Edge-product marginal resets: the bicyclic core determines a sharp positivity cost

Assign pairwise coprime integers a_v>1 to the vertices of a finite connected simple graph G with at least one edge, and request separate phase resets at moduli a_u a_v for each edge uv. The [fractional-fiber criterion](https://github.com/eliottcassidy2000/math/blob/3da4665ae0027e0e75fef511534f48fa68885429/research/weil-marked-tower-multiple-residue-reset-positive-window.md) reduces the minimum span to one plus the least degree of a nonzero nonnegative polynomial multiple of the root polynomial. With [b]=(1−z^b)/(1−z), that polynomial is
```
Q_G = ∏_{uv in E} [a_u a_v] / ∏_{v in V} [a_v]^(deg(v)−1).
```
The repeated roots are precisely the nontrivial a_v-th roots at edges incident to v: pairwise coprimality is what makes this product the square-free union of the demanded roots.

**No overhead exactly for a tree or a unicyclic connected graph.** For a tree, orient all edges toward a root r, so each nonroot has one outgoing edge and r has zero. Factor Q_G as [a_r] times the product of [a_u a_v]/[a_v] along edges u→v. All factors are nonnegative geometric sums. For a unicyclic graph orient toward the cycle and around it, so every vertex has one outgoing edge and there is no root factor. Conversely, if |E|>|V|, the coefficient of z in Q_G is −(|E|−|V|), ruling out the uncorrected degree.

**Exact bicyclic result.** Suppose |E|=|V|+1. Let p=min{a_v:deg(v)≥2}. If a vertex attaining p lies in the 2-core, the overhead over root count is exactly p−1. The optimal multiplier is uniquely proportional to [p]. In particular this covers every connected bicyclic graph with minimum degree two, including theta graphs, the two cycles glued at a point, and cycles joined by a path, with arbitrary subdivisions and pairwise coprime labels. It specializes to the [five-edge example](https://github.com/eliottcassidy2000/math/blob/ceb6aa79957578248b5ce0d2e9d1b9c3bdcc2bbe/research/weil-marked-tower-primitive-five-modulus-unbounded-reset-penalty.md). It also permits arbitrary small labels on attached leaves.

To see the lower bound, extract the (1−z) factors from Q_G. Every active denominator starts at order at least p, and every edge has a nonleaf endpoint, so every numerator starts at order at least p. Thus Q_G=1−z+O(z^p). Normalize a multiplier so its constant coefficient h_0>0. If deg H<p−1, the successive coefficients of Q_G H below degree p force h_0≤h_1≤…≤h_deg H, and the next coefficient equals −h_deg H<0. If deg H=p−1 the same argument forces a nondecreasing coefficient sequence, and reversing both polynomials (Q_G is palindromic) forces it nonincreasing.

For attainment at a chosen core vertex r, the graph G−r is a pseudoforest, meaning each component has at most one cycle. Indeed, removing a core vertex of degree at least three leaves at most one independent cycle in total, since each resulting core component has at least one attachment to r and any component with two independent cycles would already exhaust the full original cycle rank two, forcing each component to have at most one attachment. Removing a core vertex of degree two either breaks a cycle (remaining connected core cycle rank one), or cuts the joining path between two cycles (two components, each with a cycle). The latter assertion also follows from minimum core degree two: each component after a disconnect by a degree-two vertex must contain a cycle. Attached trees create no new cycles.

Use Hall's condition to assign every edge to a head, with demand deg(v)−1 at v≠r and deg(r)−2 at r. For a vertex subset S the number of incident edges minus its total demand is |S|−e(S)+1_(r in S). If r is absent this is nonnegative by the pseudoforest condition. If r is present it is nonnegative because every induced subgraph of a connected bicyclic graph has e(S)−|S|≤1. Total demand is |E|, so every edge is assigned. The resulting orientation gives
```
Q_G [a_r] = ∏_{u→v} [a_u a_v]/[a_v] ≥ 0 coefficientwise.
```

**General computable upper bound.** In any connected graph with a cycle, orient with every outdegree at least one (start with a spanning unicycle and orient leftover edges arbitrarily). Then the overhead is at most
```
min over such orientations of Σ_v (outdeg(v)−1)(a_v−1).
```
Each chosen orientation gives a product of geometric sums after multiplying by ∏_v [a_v]^(outdeg(v)−1). This is a minimum-cost orientation, not claimed to characterize all optimal nonnegative multiples for higher cycle rank. For a bicyclic graph it brackets the overhead between the smallest nonleaf label minus one and the smallest core label minus one; the exact case above is where the bounds meet.

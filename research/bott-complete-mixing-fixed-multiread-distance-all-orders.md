# Fixed complete mixing probes: exact costs at every distance

Extend the [tetrahedral repeated-read benchmark](https://github.com/eliottcassidy2000/math/blob/5836836064e35db8a1cce781b273b8132793f194/research/tetrahedral-mixing-fixed-repeats-exact-all-errors.md) to every K_n, n≥3. The unknown edge word has prescribed boundary. Let d=2e+u+1 for e wrong answers and u known erasures. A fixed schedule gives an integer multiplicity w to each edge and succeeds exactly when every simple cycle has total weight at least d, as in the [cycle-distance criterion](https://github.com/eliottcassidy2000/math/blob/7f1f70f3ca41a322beb3e0e4de77379ef14eff0c/research/bott-mixing-graph-noisy-fixed-probes-cycle-distance.md). For E=binom(n,2), the minimum total weight is
```
d=1:     E−n+1
d=3k:    kE
d=3k+1:  (k+1)E−floor(n²/4)       (k≥1)
d=3k+2:  (k+1)E−floor(n/2)        (k≥0).
```
In particular one bad answer plus one erasure uses 2E−floor(n²/4), not a uniform reread. These are fixed edge schedules, not minimax adaptive schedules.

## Constructions and low-edge exclusion

For d=1 leave a spanning tree unread. For d=3k the sum of triangle constraints gives kE, and choosing every weight k attains it. At d=3k+1 give weight k to edges of a balanced complete bipartite graph, k+1 to the others. Triangles have at most two low edges; cycles of length at least four have weight at least 4k. At d=3k+2 give weight k to a maximum matching and k+1 to other edges. Triangles then have at most one low edge; a longer cycle of length s has weight at least ks+ceil(s/2), which suffices even for k=0.

For lower bounds in the last two cases, induction on n disposes of any edge below k. If its weight is w≤k−1, its n−2 triangles require the sum of the two other weights at each third vertex to be at least d−w. Add the inductive optimum on the remaining K_(n−2). The added cost is at least w+(n−2)(d−w), minimized at w=k−1. For either formula this is **n−3 more** than its proposed two-vertex increment. The bases n=3 and n=4 follow from one triangle and from summing all four triangle inequalities (the constructions attain them). Thus no optimum on n≥5 uses weight below k. If k=0 this step is unnecessary.

## The two nonuniform residues

For d=3k+1 the edges of weight k form a triangle-free graph, so [Mantel's theorem](https://www.cs.elte.hu/~lovasz/combook.pdf) bounds their number by floor(n²/4). All other edges cost at least k+1. Hence for n≥5 the balanced bipartite construction also characterizes the optimum schedules, up to its named cut.

For d=3k+2 let G consist of the weight-k edges. Again G is triangle-free. Any pair at graph distance exactly two in G requires weight at least k+2 in the probe bank. Write e(G)=a, b for the number of unordered distance-two pairs, and n₀ for the number of nonisolated vertices. We show 2b≥2a−n₀. At an active vertex v, its distance-two degree is at least max_{u~v} deg(u)−1, since all neighbors of a chosen u except v are at distance two. Summing and replacing maxima by means gives
```
2b + n₀ ≥ Σ_active v (Σ_{u~v} deg(u))/deg(v)
         = Σ_edges uv [deg(u)/deg(v) + deg(v)/deg(u)] ≥ 2a.
```
The probe cost is at least (k+1)E−a+b, hence at least (k+1)E−floor(n/2). This distance-two accounting is needed: triangle-freeness alone would pay for too many cheap edges.

For even n≥6, equality forces no isolated vertices, constant degree on each component of G, and distance-two degree exactly deg(v)−1. Then neighboring vertices of any v have identical lists of neighbors: each list minus v fills the whole distance-two set of v. Two-step transport therefore makes each connected component a balanced complete bipartite graph. Conversely a partition into such components gives all the triangle equalities if its distance-two edges have weight k+2 and all remaining non-G edges have weight k+1. At k≥2 longer cycles are automatically safe. At k=0 or k=1 a nontrivial bipartite component with side size ≥2 has a four-cycle of weight 4k<3k+2; hence only a perfect matching works among optimal even schedules. At d=3k, for n≥5 equality forces uniform weights: equal triangle sums imply, fixing distinct a,b, that the differences w_ai−w_bi for i outside a,b sum to zero in every pair and therefore each is zero.

## Adaptive scope

The [odd-order adaptive result](https://github.com/eliottcassidy2000/math/blob/5ad8a5f1e46bb0b3df98fca32a5a13c6bd65e2bb/research/ramanujan_odd_complete_mixing_graph_minimax_one_lie.md) attains the lower one-lie budget from n=11 onward; the [prefix obstruction](https://github.com/eliottcassidy2000/math/blob/8ea87dbaf5d7654ec1236e5554e77a1239c8fe1d/research/bott-odd-mixing-one-lie-small-orders-and-adaptivity-prefix.md) explains why that improvement cannot be relegated to a final three-query cleanup. The formulas here instead give the full fixed benchmark at all error and erasure budgets.

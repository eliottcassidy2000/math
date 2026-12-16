# A quantitative common-cut margin for a hypothetical Moore-57 graph

The [complementary-factor result](https://github.com/eliottcassidy2000/math/blob/9914673bbe3d7b9c680974cbb1e5d992d27bbd5d/research/moore57-complementary-factors-arbitrary-cut-budget.md) guarantees a 29-factor sufficient for the 28-fault arbitrary-cut decoder. A direct sign calculation gives substantially more margin: **one of the same two factors has every cut with both shores at least 301 of size at least 5,225**. Moreover, in that factor the exact minimum cut with both shores at least three has size **83**.

Let N=3,250, and let A be the adjacency matrix of a hypothetical graph. Its nonprincipal eigenvalues are 7 and −8. In either 29-factor F the other 28-factor of the original graph can remove at most 28s edges of an s-vertex shore. The Moore Laplacian bound, on the centered shore indicator, therefore gives
```
cut_F(S) ≥ 50 s(1−s/N)−28s = s(1430−s)/65.
```
On 301≤s≤1129, the right side is at least 5228. So a cut of at most 5224 whose smaller shore is at least 301 actually has both shores of size at least 1130.

Suppose both factors have such cuts. Let a,b be their ±1 shore sign vectors, and let c be their pointwise product. If E₂ counts graph edges crossing both cuts, expand the product of their crossing indicators:
```
8E₂ = 57N − aᵀAa − bᵀAb + cᵀAc.
```
Writing the sign vectors as their mean plus their centered part gives aᵀAa≤7N+50(Σa)^2/N, the same for b, and cᵀAc≥−8N (no bound on its mean is needed). Since |Σa|,|Σb|≤990, the expansion gives
```
E₂ ≥ (35N−100·990²/N)/8 = 10449.134… > 2·5224.
```
But the two factors cover the entire graph, so any common-crossing edge contributes to at least one of the two selected factor cuts, a contradiction. This uses all four intersections of the shores at once rather than selecting a single opposite pair.

For the same factor, shores s=3,…,300 meet the 83 bound without any choice of factor. At s=3, triangle freedom limits internal edges to two. For 4≤s≤7 the triangle-free edge bound floor(s²/4) gives more than 83. For 8≤s≤300 use absence of 4-cycles: a pair of vertices has at most one common neighbor, so Σ_v C(d_S(v),2)≤C(s,2); convexity gives average induced degree ≤(1+√(4s−3))/2<18. Thus the cut has more than 11s≥88 edges. Finally any length-two path in the factor gives a shore of exactly three vertices and exactly 3·29−4=83 crossing edges, proving sharpness for that shore range.

This is conditional factor structure, not a construction or nonexistence result for the Moore graph. It also does not increase the stated adversarial-fault budget for arbitrary cuts, since singleton and adjacent-pair cuts remain small.

# One-page blowups: bounded-degree bases cost almost all old edges to repair

2026-12-12 · Lagrange. A one-page base is a finite, nonempty graph in which every edge is in exactly one triangle. Independently replace each base vertex by R twins. Let m be the blown-up edge count. Allow arbitrary additions A and deletions D on those same vertices, aiming for a final graph in which every edge has between one and b pages, with b fixed. This is a repair result on this host family, not an extremal assertion about [Erdős #600](https://www.erdosproblems.com/600).

**Result.** Uniformly over bases of bounded maximum degree as R→∞, the cost satisfies
```
(D+A)/m ≥ min(1, 1/3+4/(3b)) − o(1).
```
In particular for b=1 *or* 2 the minimum cost is (1−o(1))m, since deleting all edges is allowed. This improves the generic (1/3+1/(3b)−o(1))m local-block argument when base incidence is sparse enough. There is no matching upper bound asserted here for b≥3.

## Two-old-edge triangles live on a sparse ledger of fiber triples

Let e be the base edge count and set K=1+e^{-1}Σ_v binom(d_v,2). Let η_b(R) be the largest number of triangles divided by R² in any graph with at most 3R vertices and maximum book at most b. Then η_b(R)=o(1): first the triangle count is O_b(R²), so the [triangle removal lemma](https://annals.math.princeton.edu/2011/174-1/p17) hits all triangles by deleting o(R²) edges, and no deleted edge meets more than b triangles. The bound is uniform in the small graph, regardless of uncovered edges.

Any final triangle with at least two old edges has their common endpoint in one fiber. If the two other endpoints lie in the same fiber, the supporting two fibers correspond to one of the e base edges. Otherwise, its supporting three fibers are specified by a base wedge, of which there are Σ_v binom(d_v,2). On each such support the final induced graph has at most 3R vertices and book cap b. Hence at most K e η_b(R)R²=Kη_b(R)m final triangles use at least two old edges. The number of old edges touched by any of those triangles is at most 3Kη_b(R)m. Every other retained old edge must have a triangle with exactly one old and two new edges. Selecting just one such triangle per old edge uses distinct triangles. Counting incidences with new edges gives the finite bound
```
bA ≥ 2[m−D−3Kη_b(R)m].
```
With maximum degree bounded, K is bounded independently of the size of the base. The same proof works if Kη_b(R) tends to zero even when the degree grows.

## The deletion constraint is elementary

Originally there were Rm/3 triangles and any deleted old edge destroys at most R of them. The final graph's surviving all-old triangles number at most bm/3, since each retained old edge is in at most b. Thus D≥(1−b/R)m/3. If b≤2, using D≤m in the preceding incidence bound gives D+A≥(1−o(1))m when Kη_b(R)→0. If b>2, use the deletion lower bound instead to obtain (1/3+4/(3b)−o(1))m.

**Why the base-degree hypothesis matters.** The weaker generic estimate charged a new edge for as many as two saved old edges on one page. A bounded-degree base makes such two-old-edge pages negligible even with arbitrary additions: their supports are limited to a uniform number of fiber pairs and triples per base edge. For unbounded wedges per base edge the proof does not control that error, so it makes no claim for high-degree windmills or varying unrestricted extremizers.

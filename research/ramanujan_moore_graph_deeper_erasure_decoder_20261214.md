# Deeper erasure decoding in diameter-two Moore graphs

This sharpens the [two-step deficit decoder](https://github.com/eliottcassidy2000/math/blob/d231dc2f1a76520ab5a3e4f32433ad911f1d32bc/research/ramanujan_named_two_step_deficit_erasure_decoder_20261214.md) for μ=1. **Theorem.** Suppose G is a triangle-free strongly regular graph with parameters (k²+1,k,0,1). Given its induced graph on named visible vertices and the parameters, any r=k+1+t erased vertices can be reconstructed, fixing the visible names, provided t≥1 and k≥3t+4. In particular Hoffman–Singleton permits nine erasures, and a hypothetical degree-57 Moore graph permits 75. Smaller r are recovered by the same procedure or the base theorem.

At any step let s be the current erased count and τ=s−1−k. For τ≤0 use the base theorem (its equality case applies since k≥7). Otherwise, assume there is no visible vertex with exactly one erased neighbor. Fix an erased vertex w of erased degree d. In the visible graph, its k−d neighbors all have at least one other erased neighbor. A nonadjacent erased pair has exactly one common neighbor, and adjacent ones have none. Thus
```
Σ_(visible x∼w) (|N(x)∩erased|−2) + b_w ≤ τ ,
```
where b_w counts erased vertices at distance two from w via an erased vertex. Indeed the sum of |N(x)∩erased|−1 over the visible x is at most s−1−d−b_w. There is no multiplicity in b_w by μ=1.

In particular d≤τ+1: if w has an erased neighbor u, the other d−1 erased neighbors of w are pairwise distinct, nonadjacent to u, and at distance two from u inside the erased graph. Therefore b_u≥d−1. At most τ of w's visible neighbors can have erased degree greater than two. Every erased vertex thus has at least k−2τ−1 visible neighbors of erased degree exactly two. No two of these rows have the same pair because μ=1. Separately every nonzero row has erased degree at most τ+2, applying the displayed bound to any erased neighbor in that row.

From the visible two-step deficit Gram matrix, choose τ+3 rows of diagonal two whose mutual entries are one; such a family exists by the previous count. Since τ≥1 it contains at least four distinct pair types, so they all share one erased endpoint. Any other row meeting all of them must contain that endpoint: otherwise it contains their τ+3 distinct other ends, above the τ+2 bound. This recovers the complete column, not just its restriction to pair rows. Add the erased vertex to the visible graph; recompute and repeat until ordinary singleton decoding finishes. The initial choice and every subsequent choice are forced to be correct in any completion. For polynomial time do not enumerate (τ+3)-subsets: pick four pair rows as possible seeds, collect the pair rows meeting all four, and accept the first star with at least τ+3 rows.

For k=7 the theorem gives t=1, hence r=9; for k=57 it gives t=17, hence r=75. This is a reconstruction result given the Moore parameters, not an existence proof or a bound for marked Erdős #151 hosts.

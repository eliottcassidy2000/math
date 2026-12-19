# Perfect matchings retain a sharp two-thirds of a common layer bill

In [Hadamard's fractional missing-pair model](./absolute-shtuka-fractional-layer-odd-cycle-height-optimizer.md), the exact optima can use odd cycles. Across all complete even boards with nonnegative marked edge prices, however, an ordinary perfect matching always gets **at least two-thirds** of the best fractional bill. The bound is sharp already for two valuation triangles. At a single prime there is also an exact original-column matching price, which exposes the residual parity losses at every depth.

Use the scale in which each vertex has total edge weight one: the common layer probability is this edge weight times 2/N. Let F be the maximum weighted fractional total and M the maximum weighted perfect-matching total, with w_ij≥0. Take an optimal extreme fractional solution, made of single edges and odd cycles with half-weight edges. Keep the single edges. On a cycle of length ℓ=2s+1 remove a uniformly random vertex and take the unique alternating perfect matching of the remaining path. By rotation, each original cycle edge is selected with probability s/ℓ. Thus that cycle retains on average the fraction (ℓ−1)/ℓ of its fractional bill. Finally pair the leftover vertices arbitrarily: the number of odd cycles is even since the total number of vertices is even, and all new pair prices are nonnegative. Taking expectation gives
```
M ≥ F − Σ_(odd cycles C) [ Σ_(e in C) w_e /(2|C|) ] ≥ (2/3) F.
```
No assertion for an arbitrary restricted support graph is needed; completion uses the complete missing-pair board. Apply the bound to a single valuation, any nonnegative weighted prime sum, or log absolute determinant. Hadamard's two high-price triangles and zero crossings realize equality.

## Exact single-prime matching price from the residue tree

At a fixed prime p write w_ij=v_p(y_i−y_j), with distinct integral marks. At each depth d≥1 partition vertices by y mod p^d. A matching contributes one unit at this depth for each matched edge wholly inside a class C. There can be at most floor(|C|/2) such edges there. These simultaneous upper bounds are **all attained by the same perfect matching**: work upward from singleton leaves, pair the unmatched representatives of children inside each parent, and forward the at most one vertex left over. At the root the total is even, so none is left. Already chosen internal edges are never broken. Therefore
```
M_p = Σ_(d≥1) Σ_(classes C at depth d) floor(|C|/2).
```
The true expected valuation of the uniform law on the resulting matching is (2/N)M_p.

For a fractional law, a nonsingleton class can contribute at most |C|/2 and a singleton contributes zero internally. Hence
```
0 ≤ F_p−M_p ≤ (1/2) Σ_(d≥1) #{odd classes of size ≥3 at depth d}.
```
This parity bound and the universal two-thirds bound complement each other. For a balanced 2×3 example with only two size-three classes through k levels and no other positive valuation, the displayed additive bound is exact. For general fractional laws the layerwise upper bound need not be jointly attainable: an odd parent with a deep paired child and one singleton cannot simultaneously fill the parent fractionally and keep the full deeper pair.

The [projective valuation tree](./absolute-shtuka-rank-two-minor-valuation-ferrers-tree.md) similarly counts a determinant by its shared prefix, but totals all named pairs rather than optimizing a matching. The [Boolean primewise gap](./absolute-shtuka-primewise-layer-entropy-gap-arbitrary-factor.md) prices unrelated primes with incompatible best matchings, whereas the bottom-up construction here is strictly one-prime. The [conditioned transport sampler](./absolute-shtuka-source-height-optimal-transport-conditioned-matching.md) retains the determinant signs after a layer has been chosen; this note only prices the common layer law. It is not an arithmetic height theorem.

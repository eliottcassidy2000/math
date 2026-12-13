# A small address pool forces many page-support vertices

The [active-address theorem](https://github.com/eliottcassidy2000/math/commit/29c913598c062f67fca9380acd08d29c03397964) counts witnesses, and the [entropy tradeoff](https://github.com/eliottcassidy2000/math/commit/65f091afca939c195bbe8cdf5df2ba709912d474) counts their actual incidences. They do not by themselves count the other vertices that support the pages of those incidences. The [shared-helper construction](https://github.com/eliottcassidy2000/math/commit/6f19ca63d8d8292fbc06c9a1790237bc708b809a) shows why that distinction matters.

Let U be any marked patch in a one-page graph whose induced subgraph is also one-page on every one of its edges. An exterior vertex is active if it sees at least two vertices of U. Let A be the active set and S the set of exterior vertices seeing exactly one vertex of U. Choose any subset B of the active set and count I incidences between B and U; any prescribed subset of those incidences may be counted instead.

**Support ledger.**
```
|S| ≥ I − 2 e(B) − e(B, A\B) ≥ I − |B|(|A|−1).
```
The first bound can be sharpened by counting only exterior edges whose two ends have *exactly one* common neighbor in U. There is no independence or degree assumption on the exterior.

## Proof

No exterior vertex can see two ends of an old edge of U, since it already has an internal page. Consequently the page of an incidence xu (x in B, u in U) has a third vertex y outside U. This page uses an exterior edge xy, and y has a neighbor in U.

If y is active, charge to xy. This edge has only one page in the entire graph, so it takes at most two incidence charges if its ends both belong to B, and at most one if only x belongs to B. Its ends cannot have another common neighbor in U. If y sees exactly one site u in U, charge to y instead. It can take only one charge, since the edge yu has exactly one page. Thus uncharged incidences after using the active-to-active capacities require distinct singly adjacent vertices. Bounding those active capacities by 2 binom(|B|,2)+|B|(|A|−|B|) gives the second inequality. A singly adjacent vertex is not necessarily degree two in the entire host.

## Consequence for row/column address shields

For an h×b private-tip grid, choose B to be the disjoint union of the row–tip and column–tip witness pools. Write their sizes as N_r,N_c, and put N=N_r+N_c. With δ_r,δ_c the smaller inverse binary entropy values at log₂(h)/N_r and log₂(b)/N_c respectively, the entropy theorem gives
```
I ≥ hb (N_r δ_r+N_c δ_c).
```
It follows that the number of singly adjacent support vertices is at least this last expression minus N(|A|−1). In particular:

- If h,b→∞, both address ratios are in fixed proportional regimes, and total active pool |A|=o(hb), then **nearly the whole entropy incidence bill must also be paid in distinct supporting vertices**. Near-minimum address budgets this is (1/2−o(1)) hb(N_r+N_c). The independent-star constructions attain the corresponding leading term: their per-incidence satellite cost is exactly one, their non-tip incidences are lower order, and the total number of their active witnesses is N+O(1).
- If instead total exterior size is O(hb) and the address ratios stay bounded, then total active count is Ω(hb). More precisely `|A| ≥ 1 + hb(N_rδ_r+N_cδ_c)/N − |S|/N`. At nearly minimum address budgets this forces `|A| ≥ (1/2−o(1))hb` even though the two designated address pools have only logarithmic size. Cheap support therefore requires a macroscopic separate pool of exterior vertices seeing several grid sites; it cannot be explained by clever reuse within the small list of addresses.

For a control, an independent star has no active-to-active support edges and pays one singly adjacent satellite per membership, giving equality in the first ledger. Helpers that see several grid tips belong to the active set and are charged there, not mistaken for private satellites. This is an exterior resource theorem, not an insertion or deletion scheme for an arbitrary bounded-gap Erdős #600 host.

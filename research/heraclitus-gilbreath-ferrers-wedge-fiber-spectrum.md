# Exact marked-height fibers on the Ferrers staircase

This answers the staircase handoff from the [parity cut theorem](https://github.com/eliottcassidy2000/math/blob/feb119062adec361267064aa499298c0f7aefda1/research/heraclitus-gilbreath-cap-three-marked-parity-cut-graphs.md). Take a cap-three integer height at every vertex and prescribed parities, one on each of the shores of a bipartite comparison graph H. Each site has an extreme bit: 1 means the appropriate endpoint (0 or 3), 0 means the appropriate interior value (2 or 1). The edge read is whether absolute difference is 3. It is exactly the induced-edge set of the extreme vertices.

## Why a single positive read changes a staircase

For a nonempty attainable mask F, the vertices P incident to F must be marked and cut edges inside P must be exactly F. All outside neighbors of P are unmarked. The remaining marks form an independent set in the residual graph H−N[P]. These residual bits are all freely and independently choosable for *every* nonempty mask iff H has no induced pair of disjoint edges (2K₂). Indeed, any remaining edge together with any edge of F induces a 2K₂. Conversely an induced 2K₂ leaves its second edge in the residual graph when only the first edge is prescribed. In particular this identity characterizes the Ferrers/chain graphs by their nonempty-mask fibers, though the empty mask need not have a free fiber.

## Full spectrum for the Young staircase

Number each shore 1,…,n and compare row i with column j iff j≤i. A nonempty mask F has least incident column c and greatest incident row r. Necessarily c≤r. Row r is adjacent to all marked incident columns, and column c to all marked incident rows. Thus a mask with these endpoints is specified uniquely by a row subset and a column subset of [c,r], containing r and c respectively. The number of such masks is 4^(r−c). Everything in [c,r] is either pinned by that mask or forced unmarked. The remaining rows i<c and columns j>r are freely choosable, because no edge joins them. Hence every one of those masks has exactly 2^(n−1−r+c) lifts.

Consequently at width w=r−c there are (n−w)4^w distinct positive masks, with 2^(n−1−w) lifts each. The largest positive fiber has size 2^(n−1). The unique lifts occur exactly at c=1 and r=n: there are 4^(n−1) such assignments, precisely one-quarter of all assignments, for n≥1. The all-zero mask is different: if the largest marked row is r≥1 there are 2^(r−1) row subsets and 2^(n−r) column subsets; if there are no marked rows there are 2^n column subsets. Its fiber therefore has size (n+2)2^(n−1).

These formulas were independently enumerated over all 87,380 extreme-register assignments through n=8. The result applies to the marked integer comparison layer and its triangular board geometry. It concerns neither prime realization nor any stationary cellular-automaton trace.

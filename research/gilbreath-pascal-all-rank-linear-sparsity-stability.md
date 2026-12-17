# All-rank support stability near the sharp Pascal endpoint budget

Start from the [random-order sharp endpoint budget](https://github.com/eliottcassidy2000/math/blob/feaf3a4592d12ed44967097538009fc7bd07596c/research/gilbreath-prime2-sharp-endpoint-budget-at-fixed-binary-rank.md). The [digon stability proof](https://github.com/eliottcassidy2000/math/blob/dc30712f4286981152816a40045533bd0e7427b0/research/gilbreath-pascal-coordinate-sparsity-linear-defect-stability.md) handles the first regime with a much better constant. For general ranks the atlas [rolling-overlap register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-rolling-overlaps-golden-memory-and-label-gauges.md) suggests retaining named local orientation defects instead of comparing only counts.

Let a matrix over any field have support matching number m, rank r≥1, and N nonzeros. Put q=floor(m/r) and E=N−[(2q+1)m−q(q+1)r]. Fix any maximum matching and identify its rows and columns along the matched diagonal.

**Theorem.** In the matched submatrix, deleting at most
```
[(q+2) + 9·binom(6q+3,3)/(q(q+1))] E
```
named matched positions (delete each row and its matched column) leaves a disjoint union of complete square supports. In the binary case the surviving blocks are all-one and have rank one. The deletion bound is O(qE), linear in the excess for every fixed density ratio. We do not claim its constant is sharp; in particular it does not improve the sharp q=1 result. At E=0 the original matrix, after permutations and removal of empty rows/columns, consists of the balanced rank-one squares, over any field.

## Exact charge for bad degrees

Write d_i for the row support sizes in the matched submatrix B, Δ=r−Σ_i(1/d_i), and O for entries outside B. The random-order triangular minor gives Δ≥0. Subtract the secant to 1/d through q and q+1 to obtain
```
E = O + q(q+1)Δ + Σ_i (d_i−q)(d_i−q−1)/d_i .
```
Every term is nonnegative. For d≥q+2 the last summand is at least 2/(q+2). Apply the same identity to the columns. There are at most (q+2)E matched positions whose row or column degree exceeds q+1. Mark them for deletion. On the remaining positions every vertex has at most q outgoing and q incoming off-diagonal neighbors **in the original matched submatrix**, including neighbors already marked.

## A local improvement of the triangular minor

View the off-diagonal support as a directed graph on matched positions. A bad gadget is either an asymmetric pair, or a triple with two bidirectional edges sharing a middle and no edge between the two leaves. Take a maximal vertex-disjoint collection of bad gadgets outside the marked set.

Order all matched positions uniformly at random. Keep a row when its matched column is earliest in its support; these rows form a triangular minor. Call a gadget active if its vertices precede all its external in- or out-neighbors, and its internal ordering is the bad one: the head first for an asymmetric edge, or the middle first for a triple. Conditional on that event exactly one of the gadget rows was kept. Every external row with an edge into the gadget necessarily failed the original earliest-column test, because that edge goes to an earlier column. External retained rows adjacent to the gadget can therefore only receive arcs *from* it, and must lie after all its vertices. Replace its one kept row by both endpoints in the correct order, or by both nonadjacent leaves. This adds one independent pivot: the enlarged induced directed graph on retained positions is still acyclic, by putting the added rows at the first gadget position with a valid internal order. Active gadgets cannot be adjacent to each other, since each would then need its vertices to precede the other's. Thus these improvements apply simultaneously, with no double counting.

A gadget has at most 6q external neighbors. Its activation probability is at least 1/[3·binom(6q+3,3)]: require all 2 or 3 vertices first in the order of its closed incident neighborhood, then the bad internal ordering (probability 1/2 or 1/3). The expected number of extra pivots cannot exceed Δ. Hence the number of gadgets is at most 3·binom(6q+3,3)Δ. Delete their at most three positions each. In the survivor graph there is no asymmetric pair and no induced bidirectional path of length two; every connected component is a complete bidirectional graph. This proves the claim.

At equality there are no discarded or outside positions, the blocks have row degrees q or q+1, and the original total rank is at least the block count. Since every block contributes exactly one to the reciprocal sum, that count is r and all blocks must have rank one. This also proves equality rigidity over fields where the nonzero entries are not literally ones. No part of the argument asserts that actual prime routes realize or exclude the required endpoints.

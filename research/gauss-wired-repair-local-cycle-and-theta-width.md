# Local-cycle repair bounds and the exact parallel-path width law

This extends [Cauchy's girth and cactus law](./cauchy-wired-repair-girth-and-cactus-width.md) beyond blocks with edge-disjoint cycles. Leg margins are P=p^a and all name margins are multiples of P. The budget L bounds total p-adic Smith loss at batch endpoints. Width is maximum change in one cell.

## Edge-local modular obstruction

For an edge e of the allowed bipartite graph let 2g_e be the shortest cycle containing it (∞ for a bridge). In every state with loss ≤L, the e-entry is divisible by
```
p^max(0,a−floor(L/g_e)).
```
A bridge is thus always a multiple of P. For endpoints differing on e, some batch must change it by at least the displayed power. This replaces the global girth in the lower bound by the length of a shortest cycle through a cell that actually changes.

Proof: if the e-entry has valuation j<a, keep **all** edges of entry valuation at most j. The edge e cannot be a bridge in that subgraph: otherwise a cut in the full graph has e as its only crossing entry not divisible by p^(j+1), contradicting the signed cut sum, a multiple of P. Thus there is a cycle containing e in the retained subgraph. Each leg on that cycle has a cell of valuation at most j, so its multinomial loss is at least a−j by merging the other cells and using the binomial valuation. There are at least g_e such legs. This gives the divisibility. Using the cut, rather than only vertex degrees in the minimum-valuation subgraph, is what allows valuations at arbitrary levels to be mixed.

## Exact law on overlapping parallel paths

Take any number of internally disjoint even paths between two **name** vertices, path i of length 2ℓ_i. Every internal name vertex and every leg has margin P; the two common name vertices split the total remaining margin in multiples of P. Thus path i has a single register x_i with alternating entries x_i,P−x_i and the sum of the x_i is a multiple of P. Each zero-loss state has x_i in {0,P}.

For two distinct zero states let
```
b = max_(i with different endpoints) ( ℓ_i + min_(j≠i) ℓ_j ).
```
Their exact smallest repair width is p^max(0,a−floor(L/b)). The lower bound follows from the local obstruction, since every edge of path i has g_e=ℓ_i+min_(j≠i)ℓ_j.

For the upper bound, pair a surplus path with a deficit path. Exchange their contents using a shortest path as a buffer; if the buffer is not one of the pair, swap with it in the order allowed by its current zero state and then restore it. Concretely, if the surplus is P and the deficit 0, and the buffer is 0, move surplus to buffer then buffer to deficit. If the buffer is P, move buffer to deficit first, then surplus to buffer. At the end of each pairwise exchange the system is again at zero loss. Every exchange uses at most b legs. During an exchange increment by p^max(0,a−floor(L/b)) each time. Both partial registers have valuation at least that digit depth, so the charge is at most b times the remaining depth, at most L. This handles all pairs.

Example: path leg lengths (1,2,3), binary P=8, L=9, row register sum 8. Between (0,8,0) and (0,0,8) the global girth only forces width 1, and the direct exchange on the two long paths uses width 4. The exact width is **2**: use the shortest register as a temporary destination, then empty it into the longest one. Thus the useful choice is neither the global girth nor the original differing cycle; the available buffer has to remain named.

An independent exact breadth-first replay checked 14,244 endpoint/cap/width comparisons with (p,a) in {(2,2),(2,3),(3,2)}, among path-length profiles (1,1,2), (1,2,3), (2,3,4), and (1,2,3,5). It enumerated all register vectors in [0,P] with each legal nontrivial row sum, kept vectors under the cap using Σ_i ℓ_i(a−v_p(x_i)) on partial registers, and joined every pair of vectors at distance at most the test width in the max norm. Thus the check allowed simultaneous changes on more than two paths, not just the swaps used in the upper proof.

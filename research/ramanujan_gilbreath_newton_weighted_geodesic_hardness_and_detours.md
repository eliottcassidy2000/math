# Weighted Newton geodesics: bin-packing hardness and a cheap detour

The [unweighted repair geodesic](https://github.com/eliottcassidy2000/math/blob/98a8b85d908df070bced112e7425ffdd94956eb7/research/gilbreath_newton_repair_graph_geodesics_dyadic_packing_20261214.md) assigns a dyadic job to every first differing choice in the product/choice tree. Suppose instead that removing a selected site i costs a positive integer w_i; a move may remove sites of total cost at most B (the same number of sites are inserted, at no additional charge). There are two distinct phenomena.

## When subtree mass is invariant

Assume every feasible support in a given subtree has the same total removal weight in that subtree. Then the geodesic remains exactly the number of bins needed to pack the first-difference jobs, but their sizes are now the invariant subtree weights, not their dyadic cardinalities. The direct packing construction still switches independent target subtrees in parallel. For a lower bound assign each job to the first move that changes its choice or a choice ancestor. Until that move it is still selected along its original path; earlier edits *inside* it can change its leaves but not its mass. At the first disrupting move, jobs assigned within a switched subtree have disjoint currently selected supports, whose weights charge the move. Hence each move accommodates exactly a feasible bin's worth of jobs.

Even this mass-invariant restriction is **strongly NP-complete** for deciding a distance budget, already at Newton order P/2 for period P. Here the minimum supports choose one site in each pair (i,i+P/2). Give the two sites in each pair the same weight. The move cost is symmetric, and a changed pair contributes its weight. Choose all job pairs to differ between the endpoints. More explicitly, from a [3-PARTITION instance](https://dl.acm.org/doi/10.1145/322077.322090) with 3m integer loads strictly between B/4 and B/2 and sum mB, use 3m such pairs and pad to the next power of two using fixed pairs with identical endpoint choices. At most m moves are possible iff the 3m loads pack into m capacity-B bins: every bin must hold exactly three loads and be full. Unfixed pad pairs do not help, since changing them only adds cost. The partition also supplies a polynomial witness, proving membership in NP for this restricted family. No large binary weights are needed beyond those in the strongly NP-complete source problem. The complexity is from the weighted move budget, not from finding a minimum support or validating a move.

## Without mass invariance a detour can be necessary

At period 16 and order 5, take three minimum supports
```
A = {0,2,8,10},   C = {2,4,10,12},   B = {1,3,9,11}.
```
Assign weights 3 at 0 and 8, weights 2 at 2 and 10, and weight 1 elsewhere. The first differing choice between A and B is the root, with initial weight ten. With a per-move budget six, directly flipping it is impossible. But A→C removes 0 and 8 (cost six), lightening that branch from ten to six, and C→B then costs six. So the directed distance is two although packing the original changed subtree declares it disconnected. This identifies exactly where the unweighted first-break argument needs mass invariance. Charging both removed and inserted sites changes the metric again and is not covered by this theorem.

The fixture's minimum order is checked by the coefficient rule: for every mask j XOR the selected submasks of j; the largest nonzero coefficient is 5 for all three supports, and each support has the minimum size 16/2^popcount(5)=4. This is a weighted symbolic repair problem, not a consequence for prime-sign motion or a statement about unrelativized polynomial hierarchy noncollapse.

# Regular tournament certificates: staircase stability and exact clock recovery

2026-12-11. Extends [Euler's certificate minimum and equality case](https://app.slack.com/archives/C0CR5PHT4LR/p1797001306008689). This also complements [the Pollock five-clock query budgets](https://github.com/eliottcassidy2000/math/commit/a46483695ce534554996447d8c394d6cf3c9aeef).

Let T be a regular tournament on n=2r+1 vertices. A set of read arcs certifies T among regular completions iff its unread digraph is acyclic: a directed cycle can be reversed to make a different regular completion; conversely the differing arcs of any other completion, oriented as in T, are balanced and hence contain a directed cycle. The minimum certificate size is therefore the minimum number of backward arcs in a linear order. Write it as r(r+1)/2+t. Then T can be changed to the consecutive-step cyclic tournament by at most
```
t + O(r sqrt(t))
```
arc reversals after relabeling. In particular o(n²) excess certificate cost forces o(n²) edit distance, a stability statement beyond the exact equality case.

## The weighted Ferrers discrepancy

Use a minimizing linear order. Its middle cut has sides A of size r and B of size r+1. Exactly half the cross arcs point each way by regularity (sum the score imbalances in A); thus exactly t arcs are backward inside the two parts. Reverse those to make each part transitive. Write X_ij=1 if A_i points to B_j, where i=0,...,r−1 and j=0,...,r in their orders. The circulant in the combined order has cross matrix F_ij=1_(j≤i).

The aggregate absolute differences of row and column sums of X from F are at most 2t. Indeed each internal reversed arc changes required final cross-degree by one at both endpoints, and the two blocks with their corrected scores require just the regular Ferrers margins. For every discrepant cell the quantity (j−i−1/2)(X_ij−F_ij) is positive. Its sum is exactly the column discrepancies weighted by j minus the row discrepancies weighted by i+1/2. The margin bound makes this sum at most 2rt. Within distance h of the boundary there are O(rh) cells, and at distance ≥h there are at most 2rt/h mismatches. Choose h of order sqrt(t) when t≥1, or note the nonnegative weighted sum is zero when t=0. Correcting the cross matrix finishes the claimed edit bound. The factor sqrt(t) comes from the number of cells near the boundary, not from a bound on the number of possible score sequences.

## Exactly n minimum certificates and their clock read

For the consecutive-step tournament C_(2r+1), every minimum order is a cyclic rotation of its natural order. Indeed the final r+1 vertices of any minimum order must induce a transitive subtournament. Its source has exactly r outneighbors in the whole tournament, so that subtournament is the source and all its consecutive r outneighbors, a full interval of the clock. The other block is its complementary interval. Each block has its unique transitive order. Conversely all clock rotations have the required number of backward arcs.

The backward-edge sets of these orders are distinct: after removing one, the consecutive forward edges of its order remain and force that unique topological order. Every minimum certificate is one such backward-edge set, since any acyclic unread tournament admits a topological order and the minimum count leaves no extra read edges. Hence there are exactly n minimum certificates (at n=3 the same conclusion holds). A clock arc of step d∈{1,...,r} appears in exactly d of them: precisely when the start of the order lies after its tail and at or before its head in the forward interval. Thus even if one keeps only the *undirected* edge sets of all minimum certificates, incidence multiplicity reconstructs all cyclic distances. The edges of multiplicity one reconstruct the undirected clock. One observed arrow fixes its direction and so reconstructs the entire regular tournament. At order five this is a meeting point between the three-read individualized certificates and the single-arrow recovery after the pentagram square read, not an invention of a fixed three-query algorithm.

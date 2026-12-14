# Where three lost contacts matter in the degree-nine typed shadow

Consider a degree-nine center in a graph of order at least 40, with exactly two free neighbors, where free means joined by an edge lying in no triangle. Retain both free neighbors; assume their combined exterior shadow has at most six vertices. Suppose the other seven link sites induce a three-vertex path and two disjoint edges. Then there is a safe ten-set if either:
- one of the seven sites loses at least three exterior slots (this may be the middle of the path or a site on either disjoint edge), or
- some site of the three-vertex path loses at least two exterior slots and a different active site loses at least one.

Here losses may be ambient degree deficits or contacts to discarded shadow vertices, reckoned against the nominal capacities (7,6,7,7,7,7,7). The hypothesis includes and extends [the three-lost-slots-at-a-path-end case](https://github.com/eliottcassidy2000/each-problem/commit/254cc1c03f0036cc20b0fd4af32e3114fe847390). It imposes no restrictions on the other free edges. It is not an unrestricted Erdős #151 result.

## Exact profile classification for this relaxation

Count 24 exterior vertices avoiding the retained isolates as in the source theorem. For each simple-parent mask, reserve its mates and simple–simple supports first. These simple supports avoid link edges, triangles and K₂,₃. Repeated nonsimple–nonsimple supports have multiplicity at most two, are on nonlink pairs, and their doubled pairs form a matching. After reservations, bound the distinct mixed pairs by the residual bipartite capacity cut. The demand for a mask of size w is 72−2w−Σ L_i exact-two visitors, with L_i the certified remaining capacities. This is a necessary test for actual counterexamples; it does not assert that a surviving profile occurs in a host.

The [exact replay](../04-computation/erdos151_typed_shadow_three_contact_patterns.js) runs that reserved-pair test on all allocations of one, two and three integral losses among the seven sites:
```
total lost slots       1   2   3
labeled allocations    7  28  84
allocations excluded   0   0  25
```
The 25 consist exactly of seven concentrated losses and eighteen ordered placements of two losses on a path site and one elsewhere. All position labels, including the middle versus ends of the path, are retained. Equal aggregate deficits are not equivalent: three slots on one end of a disjoint edge certify the swap, but two slots there and one at any other site leave a feasible chart in this relaxation. Larger losses satisfying either condition make the certificate only stronger, since smaller capacities simultaneously reduce feasible reservations and increase support demand.

## One residual matching instead of listing every nonsimple single

There is an equivalent organization of the fixed-pair reservation step. After fixing the simple-side graph H and the matching R of doubled nonsimple pairs, subtract two slots at both ends of each pair of R. On the residual parent graph retain the allowed mixed pairs and all nonsimple pairs except the reserved doubled pairs. Use each remaining pair at most once. The maximum number of residual supports is exactly a cardinality b-matching on this graph, with vertex capacities given by the residual contact slots. Add e(H)+2|R| for the reserved supports. This replaces enumeration of the single nonsimple pairs by one integral matching problem per reservation. It is not in general just the bipartite mixed cut: the residual nonsimple pairs can produce odd cycles. Enumerating the latter pairs and then taking the mixed cut, as in the replay, yields exactly the same optimum by partitioning any residual b-matching into its two pieces.

This is the placement analogue of the [parent-specific pruning calculation](https://github.com/eliottcassidy2000/math/commit/eabb06a088adecc26766f7bab878fc92462461e9): a pair spends both endpoint slots, so it cannot be priced from side totals alone. The [joint wedge capacity circulation](https://github.com/eliottcassidy2000/math/commit/458366f32035ca5f33527e1466494832e23bad8c) is a separate instance where the remaining matching/flow should see the incidence structure rather than merely a scalar budget.

# Four-point certificates completely decide repeated-amplitude chronology gluing

The [four-to-five gluing example](https://github.com/eliottcassidy2000/math/blob/ade2ec59f5444314a426adeedd0557351ec01684/research/gauss_gilbreath_repeated_amplitude_trace_census_20261213.md) shows that transitive triangle reads need not suffice. For arbitrary multiplicities of integer hot amplitudes, **triangles plus one explicit four-point family suffice**. There are no genuinely higher gluing obstructions in this marked comparison model.

## Exact local certificate

For each hot amplitude, mark its occurrences in stable order. Every dependent pair of distinct types (difference at least two) comes with its merged order as a pair projection. Direct an occurrence-comparison edge from the earlier to the later occurrence according to those projections; same-type edges follow stable order. A simultaneous chronology exists exactly when the directed graph is acyclic (take any topological sort).

A shortest directed cycle has no undirected chord: either orientation of a chord would close a shorter directed cycle. Triangles with repeated types are already transitive in their pair projection. An induced cycle of length at least four cannot have two occurrences of the same type. They are adjacent true twins in the underlying graph, so either their mutual edge is a chord or one twin shares the other's next neighbor as a chord. On distinct types the complement of the comparison graph is an induced subgraph of the consecutive-amplitude path. A chordless cycle of length at least six has complement degree at least three, impossible in that path. A chordless five-cycle has complement a five-cycle, also impossible in a subgraph of a path. Finally the complement of a chordless four-cycle is two disjoint edges. Thus exactly the following tests decide consistency:

* Any three pairwise dependent distinct types: no directed triangle among one occurrence of each.
* Any two disjoint adjacent-amplitude pairs with every cross pair dependent: no directed alternating quadrilateral among one occurrence of each. In sorted integer notation the two pairs are (a,a+1) and (b,b+1) with b≥a+3.

Gauss's five-type example already supplies the second obstruction even when all triangle checks pass. The theorem says this obstruction cannot grow to a new circuit type as multiplicities or the number of amplitudes grow. This is a descent test for the marked finite projection diagram, not a construction of absolute shtukas or a result about actual prime-order chronologies.

## Testing without an occurrence-product enumeration

For each dependent ordered pair (a,b), let next_ab(i) be the index of the earliest b after the i-th a in its pair projection, or infinity if none. These tables are monotone and take linear time in the size of their respective pair lists.

For an oriented three- or four-type cycle, compose its next tables around the loop. A directed occurrence cycle exists exactly when some initial index i returns with value ≤i. In one direction choose the earliest next occurrence at every step; monotonicity makes that chain coordinatewise no later than a given cycle. Conversely an index returned ≤i means the last step also has an edge to i, since its outgoing b indices form a suffix; this closes the cycle. Test both orientations. With u present types and a total of N named occurrences, all triangles cost O(u² N) table lookups, and all allowed quartets cost O(uN) by using that each type belongs to at most two adjacent-amplitude pairs. Neither requires a Cartesian enumeration of individual occurrences inside a configuration.

Verified against all-pair acyclicity on 4,000 sampled independent pair-projection boards, with 2,530 actual cyclic boards; the local predicate agreed every time. The same-type chain and full pair interleavings were retained throughout.

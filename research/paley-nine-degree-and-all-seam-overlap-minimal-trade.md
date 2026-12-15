# Even the full seam-overlap histogram and all degrees miss a minimal three-switch trade

This continues the [joint seam and balanced p²qr matching chart](https://github.com/eliottcassidy2000/math/blob/c75293ee8debf6684e2acea5d4bf824f33b4f726/research/paley-nine-joint-petersen-seams-and-fus-matching-chart.md). An exchange edge between disjoint duads ab and cd has a footprint abcd and a missing duad ef. There are exactly three physical switches per footprint, the three pairings of its four labels. Keep both reports: all fifteen marked-tetrahedron degrees and the histogram of all fifteen missing duads. The latter is equivalent to the complete table of simultaneous seam memberships: each switch crosses exactly the four seams in its footprint. It is also recoverable from the six single and fifteen double crossing counts by inclusion–exclusion, since the count omitting i and j is 14−X_i−X_j+X_ij.

These reports do not determine the marked repaired sphere. The minimum possible ambiguity is replacement of **three** switches by three. Here are exact witnesses on labels 0,…,5. Take the common edges
```
01-25  01-34  01-35  01-45  02-15  02-34  03-12  03-14  03-24  04-12  05-12
```
and add either
```
01-23  02-14  13-24
01-24  02-13  14-23
```
as the first or second choice. Each completed graph is a spanning tree: its 14 listed edges are distinct and a reachability check reaches all 15 duads. The three switch endpoints on each wing are the same: all six duads 01,02,13,14,23,24 are met once. The sets of omitted duads are both {05,35,45}. The chosen switches make one alternating hexagon. Thus neither the entire joint seam-membership histogram nor the entire degree vector, nor the two together, see this trade. One named lane read, e.g. whether 01–23 occurs, sees it.

**Optimality.** One replacement cannot preserve degrees unless the edge is unchanged. Two replacements preserving degrees, after cancellation, must be an alternating four-cycle: the positive and negative edges are its two perfect matchings, since the signed graph is balanced at every vertex and has four simple edges. Every positive edge is adjacent to each negative edge. Adjacent distinct physical switches cannot have the same missing duad; fixing one of the two duads and the missing duad forces the other. So no positive edge can match even one negative packet color, contradicting preservation of the footprint histogram.

**Transport interpretation.** The canonical p²qr matching remembers *which* prime belongs to which nonsquarefree divisor. The reports above retain all seam subsets and component degrees, but forget exactly that kind of marked pairing inside a footprint. In this example a small exact repair is to retain a selected physical edge, or to read an in-packet order. Matching and additive projections are therefore complementary: a proposed finite gluing record should be tested on a returning six-edge relation, not only individual squares or its full collection of seam masses. The example is finite; it does not produce a comparison functor or an arithmetic absolute shtuka.

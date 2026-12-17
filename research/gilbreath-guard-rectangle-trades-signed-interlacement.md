# A binary connectivity test for simultaneous guard rectangles

The [span-1259 example](https://github.com/eliottcassidy2000/math/blob/009948b47953556df1b749363df77cad305c2bf7/research/gilbreath-span1259-frozen-46-trades-through-five.md) distinguishes palette preservation from keeping a single cycle. Once a family of rectangle switches is known to be a legal simultaneous edge trade, connectivity is a separate **signed interlacement** calculation. It does not require recomputing prime lengths, wheel residues, or even rebuilding the switched graph.

Orient the original bipartite cycle around the circle. Each switch replaces two old edges (L₁,R₁),(L₂,R₂) by (L₁,R₂),(L₂,R₁). Assume the switches use pairwise disjoint *old edges*, and that the new edges together give a valid simple graph. Edges may meet at vertices; the positions used below are their midpoints. Form a binary symmetric matrix M indexed by the switches:

* M_ii is 1 if its old edges run in **opposite** shore directions around the oriented original cycle, otherwise 0.
* M_ij is 1 if the two pairs' edge marks alternate around the circle, otherwise 0.

Then the exact number of resulting cycles is **1+nullity_F₂(M)**. For a palette-preserving pair of rectangles, connectedness is the single bit test
```
interlace XOR (opposite_in_first AND opposite_in_second) = 1.
```
Thus if both switches individually preserve one cycle, they must not interlace to preserve one together; otherwise they must interlace. This is a criterion for connectivity, not a sufficient condition to preserve the length palette.

## Reduction to signed circuit-nullity

Identify the two midpoints of each deleted edge pair and suppress the remaining degree-two segments. The old cycle is an Euler circuit of the resulting connected 4-regular multigraph (loops are allowed). The alternatives at each marked vertex are the alternate orientation-preserving transition and the orientation-reversing one. Switching bipartite edges in the same shore direction pairs incoming halves with opposite outgoing halves, so it is orientation preserving. Opposite shore directions pair the two incoming halves and the two outgoing halves, so it is orientation reversing. The [extended Cohn–Lempel equality](https://arxiv.org/abs/0903.4405) puts diagonal 0 or 1 exactly for these two alternatives, with off-diagonal entries the Euler interlacement. It gives the displayed nullity formula. Splitting the midpoints at the selected transitions and unsuppressing the segments recovers the cycles of the trade. This reduction also explains why repeating an original endpoint in two selected edge incidences is harmless: the two edge midpoints are still distinct occurrences.

On the 46-cycle the connected pair uses old edge indices (15,24) and (21,41) in the zero-based cyclic word of the source. The order 15<21<24<41 gives interlacement. Its two diagonal bits are 1 and 0, so M has determinant one. The arithmetic exchange of the two equal-center rectangles verifies the palette separately, as before. More generally, an inventory of legal rectangle switches gives a small binary matrix for any disjoint chosen subfamily; its nonsingular principal submatrices enumerate the connected subtrades among families already certified legal. This is a topological filter on fixed-site trades, not an occurrence theorem for primes.
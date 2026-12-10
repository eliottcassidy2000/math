# The five-cube parity detector admits exactly three moved glue directions

**PROVED** in the plus-type parity detector paired with the standard first-nonzero-character block coarse lattice. The sharp-rank construction in this chart has central displacement **19** at $n=5$. The cap is not claimed for other pairs of lattices.

Use the [two-vertex gluing construction](absolute_shtuka_two_odd_cube_glue_20261210.md) and the [pivot-shadow bound](riemann_parity_detector_shadow_bound_20261210.md). The coarse action-image budget is ten. A stable detector glue submodule of dimension greater than 19 would project to at least four independent odd directions, since its even part has dimension at most 16.

## Upper bound: four pivots cost at least eleven sinks

In the five-cube, two distinct odd vertices have two common neighbors if at distance two and none otherwise. Three pairwise distance-two odd vertices have one common neighbor: after translation, the last two vertices are two-sets meeting in one coordinate. No other triple has a common neighbor. Among four vertices let $m$ count their distance-two pairs. If $m\le4$, the first two inclusion-exclusion terms give a union of size at least $20-8=12$. If $m=5$, the distance-two graph is $K_4$ minus one edge; its two triangles each contribute one and a fourfold intersection is impossible, so the union has size 12. If $m=6$, the four triangles contribute four and the fourfold intersection has size at most one, giving at least $20-12+4-1=11$. The pivot-shadow lemma applies even when the four directions are not coordinate vertices. This exceeds the budget ten.

## Lower bound: a ten-row scheduling certificate

Use the three odd sources $\{1\},\{2\},\{3\}$ and all sixteen even vertices. The ten sinks hit by the sources are the empty set and the nine pairs meeting $\{1,2,3\}$. Here $A_i$ adds coordinate $i$ if absent and $B_i$ removes it if present. The generator column specifies the common block order. Assign each hit sink to the trivial coordinate of the row indicated.

| Row | Generator | Assigned sink | Source contributing on the diagonal |
|---:|:---:|:---:|:---:|
| 1 | $B_2$ | $\varnothing$ | $\{2\}$ |
| 2 | $B_1$ | $\{2,3\}$ | none |
| 3 | $A_2$ | $\{1,2\}$ | $\{1\}$ |
| 4 | $B_5$ | $\{3,5\}$ | none |
| 5 | $B_3$ | $\{3,4\}$ | none |
| 6 | $B_4$ | $\{1,3\}$ | none |
| 7 | $A_3$ | $\{1,4\}$ | none |
| 8 | $A_4$ | $\{2,4\}$ | $\{2\}$ |
| 9 | $A_1$ | $\{2,5\}$ | none |
| 10 | $A_5$ | $\{1,5\}$ | $\{1\}$ |

For replay, for each source flip each of its five coordinates once and label the edge $A_i$ or $B_i$ according to the direction. Each of these fifteen edges has target row no later than its generator row. The diagonals on the respective sources occur twice, twice, and zero times. In the first-nonzero block model the characters in row $j$ span the dual tail $j,\ldots,10$; hence any prescribed difference supported in that tail lifts. The residual augmentation is the sum of the ten diagonal entries, so the three lifts have augmentation zero. The six untouched even sinks are assigned independent protected character residues of augmentation zero.

The three source lifts are independent modulo the invariant subspace: the detector generator differences have no common kernel on the odd subspace (each individual generator is injective on its active sources), and the ten hit sinks have independent images. The remaining six protected lifts have independent character coordinates; the ten hit-sink lifts have none. These facts give an equivariant injection of all 19 glue directions. Adjoin its graph by half-vectors as in the two-source construction. The central involution sees the full graph injectively. A putative fixed frame therefore has an unglued representative. Since every coarse action difference has zero character coordinates, its matching detector difference can use only the ten assigned sink rows. Whenever the diagonal on such a row can occur, the row's generator has just one source to its assigned sink, precisely the source listed in the table. Thus the diagonal sum vanishes for every candidate detector vector by the same even counts, precluding a fixed frame of augmentation one. The local frames persist and no rational rank has been added.

**Boundary.** This is an anchor scheduling problem with a parity condition, not just enough room in the space of invariant residues. In the five-cube the shadow of three sources uses *all* ten trivial rows, so assigning every sink strictly before its first incoming generator cannot work: the last row must be assigned a sink, and no generator is later. The four diagonal incidences are how this certificate uses the saturated budget.

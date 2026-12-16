# The formal three-switch aliases are not feasible in one Moore packet graph

Conditional on the 90-site equality layout. Keep a single initial binary cross-packet matrix X. A **feasible switch at X** means an elementary 2×2 move whose removed entries are 1 and whose inserted entries are 0 at that same X. This preserves cross degrees. It need not preserve the Moore property after the switch.

The [formal classification](https://github.com/eliottcassidy2000/math/blob/231c487ef80024b4faad0ac050f98194a5cccc28/research/moore57-support90-fixed-frobenius-double-switch-sketch.md) says that any three distinct switches with zero sum in the full pooled parity grid must share one unordered packet pair on one shore. The opposite shore uses a triangle of packet pairs or the six K₆ stars. The [cycle-distance construction](https://github.com/eliottcassidy2000/math/blob/39389f1e3e2b3d2b294db7cdd262df778943d432/research/moore57-six-star-parity-alias-compatible-all-cycle-partitions.md) shows the six-star bank alone is compatible with every allowed cycle partition. Here the **actual cross edges at X**, not those cycle distances alone, eliminate both triples.

## Color by the owner in the initial two rows

Fix the shared positive packet pair u,v. Any opposite packet appearing in a feasible switch belongs to exactly one of two colors:
```
U: adjacent to u but not v;     V: adjacent to v but not u.
```
Every feasible rectangle using u,v joins opposite colors. Consequently the triangle alias is impossible.

Within either color, the named five-anchor sets are pairwise disjoint. If two such packets share a negative support anchor, they already have that common neighbor; their shared positive owner would be a second one, a forbidden 4-cycle. All six K₆ stars intersect pairwise, so at most one of them can belong to each color. Not even two disjoint paired switches from the formal six-star matching are simultaneously feasible at X. Thus **every triple of distinct binary switches feasible at one X is seen by the full pooled parity grid**. This does not say the 40-bit compressed read also detects it.

## Common-pair aliases of arbitrary size

Represent a family of distinct feasible switches using u,v by a bipartite graph on the two colors; its edges are the unordered opposite packet pairs. Modulo two, its sum in packet coordinates depends exactly on the odd-degree opposite packets. The pooled change is zero exactly when the five-anchor union of the odd packets of color U equals the corresponding union for color V, because within each color these sets are disjoint.

If the common union is empty, the family already cancels in packet coordinates. If it is nonempty, the two color counts are equal. Every five-set on one color must meet at least five five-sets in the other color: each overlap has size at most one. Therefore there are at least five odd packets per color and **at least five feasible switches**. At equality the five switches are a matching, the two packet collections partition the same 25 anchors, and every cross-color pair meets in exactly one anchor. Conversely such a transversal among the actual two owner classes would yield a five-switch parity alias by pairing the colors arbitrarily. No existence of that transversal in a Moore equality layout is claimed.

If the switches are added as *integer moves* and must leave a binary matrix, an opposite packet cannot occur twice, because each feasible move changes both entries of its column in the same direction from X. Hence the switch graph must be a matching in that case, and packet-level telescoping disappears.

Compare the earlier [two-coordinate no-crossing calculation](https://github.com/eliottcassidy2000/math/blob/82cd5f47bd84fb25e2a8a1b754d9a416caebbaa9/research/ramanujan_moore57_core30_no_sign_crossings.md): retain the named owner and the named support anchor separately. Here they are two distinct candidate common neighbors, so girth forbids spending both on the same pair. This is a feasibility constraint on proposed readout collisions, not a construction or nonexistence theorem for Moore-57.

## The first singular shore: full parity is injective on legal 6×9 corners

This extends the [5×9 physical decoder](https://github.com/eliottcassidy2000/math/blob/2de0e37624b0ce5b2775f1c59804356505324f23/research/moore57-support90-physical-capacity-clears-small-parity-kernel.md). Suppose two proposed cross graphs agree outside an a×b corner, where a≤6 and b≤9, have the same packet degrees, and in each graph every packet's opposite neighbors have pairwise disjoint anchor sets. If they agree in the full pooled parity grid, their cross graphs are equal.

Let D be their binary difference on the corner. Let A,B be the anchor matrices of the potentially changed packets. The assumption is A D Bᵀ=0 over F₂. If A is injective, every row of D has zero anchor parity. Rows in either proposed graph cover anchors with multiplicity zero or one, so this means integer coverage agrees. Any changed row with equal coverage needs at least five lost and five gained blocks; there are at most nine available. Thus the difference is zero.

If A is not injective, a=6 and its only binary relation is the all-ones relation on a K₆ star bank. Indeed among at most five blocks any chosen block has a private anchor. In a six-block relation every block must meet its five peers at distinct anchors. Thus every column of D Bᵀ is either zero or all ones. Let T be the negative anchors giving the all-ones column. If T is empty the previous row argument applies.

A right packet may touch at most one of the six left stars in either graph. With fixed degrees and fixed edges outside the corner, every changed right packet therefore loses exactly one edge in the corner and gains exactly one. Thus the total number of lost incidences among the six rows is at most nine. If T is nonempty all six rows change, and each loses at least one edge. Some row then loses exactly one and gains exactly one; call its lost and gained right blocks P and Q.

Each anchor in P outside Q belongs to T, and there are at least four of these. At any a in T all six rows see odd parity in the change, so at least three right blocks carrying a have changed (each such block contributes at most two incidences). At each of the at least four anchors of P outside Q, the other two changed right blocks therefore cannot be P or Q. These at least eight other blocks are all distinct, since any block meets P at most once. Yet there are at most seven blocks besides P and Q in the corner. This contradiction kills T. No cycle census or packet-degree budget beyond fixed individual degrees is needed. The argument deliberately does not claim the first 6×10 corner is realizably ambiguous.

### A singular six-star shore is also rigid against ten or eleven columns

The singular argument extends to b≤11. If T is nonempty some row still has a single loss and gain (six rows with two each would need twelve changed columns). Its two blocks P,Q cannot be disjoint: five exclusive anchors in P would require ten distinct changed blocks outside P,Q, but there are at most nine. Thus their intersection has size one, |T|=8, and at least ten columns actually change.

A row with d losses and d gains has at least 2(5d−d²) nonzero anchor-coverage differences because the two families are each disjoint and each lost block meets each gained block in at most one anchor. Therefore no row has d=2 or 3 (the difference would have at least 12 entries rather than eight). There are six affected rows. Each d is at least one; there can be at most one row with d≥4 because the total losses are at most eleven. Also d≤5 because a row needs 2d distinct changed columns. At least ten columns change, each contributing exactly one loss, so the only possibility is ten columns and one row with five losses, all other rows with one. The five-loss row then uses every changed column.

At each of the four anchors of P outside Q there must be at least two other changed blocks, and no other block can occur at two of those anchors. With ten changed columns all four anchors have exactly those two others. At such an anchor, the three changed columns contribute six row incidences; all six must be odd and hence each occurs exactly once. But the five-loss row is incident to every changed column, including all three at this anchor. Contradiction. This extension concerns the **singular six-star bank**; the preceding general 6×9 statement did not require that bank.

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

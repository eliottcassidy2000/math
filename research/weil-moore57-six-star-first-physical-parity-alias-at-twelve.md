# The six-star physical parity threshold of twelve is sharp in the local model

The [six-star veto through eleven opposite packets](https://github.com/eliottcassidy2000/math/blob/ebfb28488b49dcd0d003ed3fca23da4f1dddc6db/research/ramanujan_moore57_feasible_switch_aliases_need_five.md) has a matching construction at **twelve** in the local five-anchor model. Use two binary, degree-preserving cross-packet graphs, disjoint neighbor blocks, and no cross four-cycles in either graph. They have the same pooled parity but their integer pooled grids differ in **72 entries, all of magnitude two**. This construction does not supply a full Moore graph or its exterior.

## Choose names and anchor lists

Call the six stars three pairs `(g,0),(g,1)` for g=0,1,2. Their anchors are the usual 15 unordered pairs of the six stars, an anchor belonging to exactly those two star blocks.

On the opposite shore put four packets (g,i) in each group g, with i=0,1,2,3. Split the four into two with bit b(i)=0 and two with bit b(i)=1; for concreteness let b(i)=i mod 2. Within a group give one pair anchor to each opposite-bit pair of packets. These four pair anchors of each group give two anchors per packet. There are twelve pair anchors on this shore.

Give the remaining anchors by triples of packets
```
((0,i),(1,j),(2,i xor j)),  with j ≠ φ(i),
φ(0)=0, φ(1)=2, φ(2)=3, φ(3)=1.
```
There are twelve triples. The excluded four are a transversal: φ and i xor φ(i) are permutations of the four labels. Therefore every packet belongs to exactly three triples, hence has exactly five anchors including its two pair anchors. A pair of distinct packets meets at most one anchor: same-group pairs can meet only at their named pair anchor; different-group pairs determine at most one triple by the XOR relation. Same-group equal-bit packets are disjoint as blocks.

## Switch and compare pooled grids

In the old graph, each packet (g,i) is adjacent to the star (g,b(i)); in the new graph it is adjacent to (g,1−b(i)). Opposite packets have degree one and stars degree two in both graphs. The two neighbors of any star are same-bit packets in its group, and hence are disjoint as anchor blocks. Consequently there is no anchor-caused four-cycle. The cross graphs themselves plainly have no four-cycle, since one shore has degree one. These are disjoint group transfers, not a permitted claim about a full Moore completion.

At an opposite pair anchor the signed coverage change on the six stars is zero: the two packets transfer in opposite directions along the same star pair. At an opposite triple anchor the signed coverage change is ±1 at every star, because one packet from each group transfers between that group's two stars. There are three positive and three negative changes. Pooling on a star anchor means summing the two corresponding changes. The sum is always even; it is +2 at the three pairs of positive stars, −2 at the three pairs of negative stars, and zero at the other nine pairs. Thus across all twelve triple anchors there are exactly 36 entries +2 and 36 entries −2, with no changes on any pair anchors or unoccupied anchors. Modulo two the transfer is invisible; modulo four it is visible.

The ingredients are a partial Latin transversal from the affine plane, balanced directed transfer within each named pair, and the distinction between [a formal six-star parity cancellation and a feasible change of neighbor lists](https://github.com/eliottcassidy2000/math/blob/a573d884bdf71063455d263a42def26e915446de/research/moore57-six-star-parity-alias-cycle-embedding-but-not-joint-switch.md). The three-switch cancellation cannot be realized physically. This construction instead distributes the transfers over twelve packets so that the anchor constraints are met. The [different eight-by-eight local obstruction](https://github.com/eliottcassidy2000/math/blob/4794901fa589ba1391f39260d63221c0c9bff6b3/research/moore57-parity-only-corner-trade-two-single-kernels.md) does not use a six-star shore.

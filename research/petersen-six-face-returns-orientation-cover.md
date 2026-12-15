# Recovering the Petersen quotient surface from its return bits

Start with the [oriented-triple dodecahedral cover](https://github.com/eliottcassidy2000/math/blob/b496cb57032a9b09af8ad10373cc5f5dbffa58a5/research/level-five-oriented-triples-dodecahedral-petersen-cover.md). Index the ten underlying triples 0 through 9 in lexicographic order from 012 to 234, use increasing cyclic order as the zero sheet, and assign to an edge the bit telling whether the zero sheet lifts to the zero or one sheet. Directly from the even-ordering rule the five bit-one edges are
```
14 17 37 38 48
```
(all other Petersen edges have bit zero). A closed walk returns to its starting sheet exactly when its edge XOR is zero, independently of the local sheet names.

Exactly six of the twelve base pentagons return; they are
```
05629   05738   08419   14657   17329   23846
```
The other six can be obtained by enumerating 5-step paths, retaining simple ones and taking the least vertex first and the lesser neighbor second. An independent check is that the closed dodecahedral map has twelve pentagonal faces, paired by deck reversal, so their projections supply exactly six distinct pentagons.

These six returning pentagons are the actual projected faces. Each pair shares exactly one edge, and each base edge belongs to two, so their dual adjacency graph is K6. At any base vertex the three face corners use its three distinct unordered incident-edge pairs, as can be read from the six words. Capping them produces a connected closed surface of Euler characteristic 10−15+6=1, hence the projective plane. The marked two-sheeted surface cover is its orientation cover, not its bipartite graph cover: the dodecahedron contains pentagons, while the all-edges-odd voltage would not lift a base pentagon to pentagons.

There is a natural strengthening of this distinction. The six facial boundaries have one mod-two relation (their sum), and rank five in the dimension-six cycle space. To see rank five, in any mod-two relation the two endpoints of each dual edge are either both chosen or both unchosen; the dual K6 is connected. Consequently the six return constraints allow only the trivial cover and one nontrivial gauge class. The oriented-triple parity realizes that unique nontrivial class. No magnitude or count beyond the six named checks is needed; forgetting which six pentagons returned would not specify the same interface.

For comparison, tracking the same bit over all simple cycles gives these explicit return/nonreturn counts, by enumeration of oriented paths with least vertex first and lesser neighbor second:
```
length       5     6     8     9
return       6     0    15    10
nonreturn    6    10     0    10
```
Thus evenness of the length is not the missing bit: every hexagon changes sheet and every octagon returns. This is a concrete counterpart to choosing which parity should be read in a degree-two odd-cycle clock.

# Sparse carriers, signed double-node cycles, and the first roles of 6 and 36

This continues [the four-vertex trijection](../trijection_four_nodes_three_edges_20261020.md), [arbitrary n−1-edge marked charts](../chanpak_trijection_one_chord_20261128/README.md), [faithful enlarged sparse encodings](../session90_even_graphs_odd_descent_20261029/trijection/SPARSE_EVEN_CARRIERS.md), [the signed metagraph lift](METAGRAPH-SIGNED-LIFTS-PYTHAGOREAN.md), and [the two-staircase square](TWO-STAIRCASES-LINE-ALGEBRA.md).

## 1. The edge budget does not imply a tree

At four vertices every simple three-edge graph is P4, K_1,3, or K3 plus an isolated vertex. The old trijection reads these in a tournament as a marked directed spanning path, a marked coherent star, or a marked directed triangle with a spare vertex. These are not a bijection between the unmarked graph and tournament class lists. Their multiplicities in the three converse-merged tournament types are (1,0,2), (3,1,1), (5,2,0), in the column order path, cycle-plus-solo, star.

For any marked n-vertex simple graph with n−1 edges, fixing directions of those edges leaves exactly binom(n−1,2) free pairs. A spanning forest with c components has n−c edges, leaving c−1 surplus edges to exchange with c−1 virtual tree bridges. With the chart choices retained this is an exact compression to a tournament on n−1 slots. If connected it is just the tree case; otherwise cycle rank equals c−1. Without marks this is not a same-order reconstruction theorem.

The same arithmetic packages the metagraph signing into sparse carriers. A simple negative triangle on three double nodes plus an isolated node is already the four-vertex three-edge carrier: its signed cycle obstructs naming the shores consistently along all three arcs. A negative loop can first be subdivided into a simple triangle, and a mixed parallel pair can be made into a triangle by subdividing one edge. Keep sign products under subdivision, then add isolated vertices to reach e=v−1. More generally a reduced signed graph with components c and cycle rank β becomes a simple Euler-characteristic-one carrier by subdivisions followed, when needed, by adding compensating tree components (if the original c−β>1 and cannot be repaired by adding trees, first join components with bridges). This is a sparse certificate for the signing, not a claim that its vertices are the original tournament vertices.

## 2. An exact signed determinant and its least legal size

Take the signed incidence matrix B of a simple signed graph with n vertices and n−1 edges: a positive edge column is e_u−e_v, a negative one e_u+e_v, up to a chosen overall sign. Its edge Gram determinant has a sharp classification:
```
det(BᵀB) = t·4^k  if the graph consists of one t-vertex tree
                        and k unicyclic components with negative cycle signs;
             0     otherwise.
```
Indeed a connected component has left nullity 1 if its signing is balanced (solve x_u=sign(uv)x_v along a spanning tree), and 0 if unbalanced. Thus column independence with e=n−1 allows exactly one tree component and otherwise only square unbalanced unicycles. A component with more edges than vertices immediately gives a column dependence. The tree's Gram determinant is t by unit maximal minors (Cauchy–Binet, delete each root row). Each unicyclic block has determinant of its incidence matrix ±2 if negative and 0 if balanced: eliminate leaves and gauge all but one of the cycle edges positive; the two surviving determinant terms differ by the cycle sign. Squaring gives the factor 4; compare [Zaslavsky's signed matrix-tree analysis](https://davinci.fmph.uniba.sk/~matok1/diplomovka/sources/Zaslavsky-former.pdf#page=23).

For a target determinant D>0, the least number of vertices for any such carrier is exactly
```
min over k>=0 with 4^k dividing D of (D/4^k + 3k).
```
Take a tree of the required size and k negative triangles to attain it. At n=6 the only nonzero determinants are 4,6,8,12. For **36=4·9**, the cheapest is **12 vertices**, a nine-vertex tree plus a negative triangle; using a tree alone would take 36 vertices. Thus 36 cannot be the determinant of one of these six-vertex five-edge carriers. The order-six metagraph's actual negative triangle transfers to the four-vertex cycle-plus-solo carrier (determinant 4), or to six vertices by hanging two more leaves off the signed cycle, still determinant 4. This is a different role for 36 from the matrix area below.

## 3. The first double-to-double line persists at every order ≥6

At order six fix spine 0→1→…→5 and reverse just the free chords 04 and 05 (least-path-mask coordinate 12, not necessarily every directed spine presentation). This board T has score sequence in the spine order (3,4,3,2,2,1). The cycle through all six proves it strong. Its chord complement has score multiset {1,2,3,3,3,3}, incompatible with converse; T's score multiset alone does not separate it from its converse. Any possible direction-reversing isomorphism must map the unique score-4 vertex 1 to the unique score-1 vertex 5. Since 0→1, its score-2 image (either 3 or 4) would have to lose to 5; both 3 and 4 beat 5. Thus T is also non-self-converse. Reflecting 04 gives the forward chord 15, so the line is black, with both endpoints double. The [small-order census](METAGRAPH-SIGNED-LIFTS-PYTHAGOREAN.md) checked no such orbit at orders 3,4,5. At six the 22 double nodes and 157 reduced edges between them form one connected multigraph, giving 136 independent sign slots for the marked superclass (not 136 freely variable choices under tournament realization).

Now prepend k≥1 transitive source vertices, and keep the old spine behind them. The padded T is non-self-converse: its first strong component is a singleton and its last is the old strong six-board. The complement remains non-self-converse by a score obstruction. With N=k+6, its first vertex has score 1, and no vertex has score N−2: interior prefix vertices have scores i (index i), the old nonfinal scores are N−1 minus their old scores ≥2, and the old final score becomes N−3. This follows from full reversal followed by spine restoration. Finally the old backward chord (k,k+5) reflects to (0,5), which is forward because vertex 0 is a prepended source. The line stays black. Thus “first at six” is a true threshold, not just the first row of a finite census.

## 4. Where 6 and 36 really meet in the construction

At order six the marked spine has **five**, not six, edges and the chord array has ten bits. After one source prepend there are six spine slots and two complementary 15-bit triangular halves. The actual padded double-node line therefore occupies a **6×6 binary square** as the paired-tiling encoding, with 36=15+15+6=15+21. The last equality is also T5+T6=36, the paired staircase-increment identity. Setting all six spine tags to 1 gives 21 ones and 15 zeros. This is an order-seven paired-tiling chart, even though its seed first occurs at order six.

There is a finer check using the [line-squaring guard](TWO-STAIRCASES-LINE-ALGEBRA.md). Put the padded backward-chord bits above the diagonal by (i,j)↦(i,j−1) and their complements below. With a zero diagonal, row parities in index order are (0,1,0,1,1,0). The guard for squaring over F2 requires equal row parities, hence the only guarding diagonals are that six-bit vector or its complement. Neither is a uniform forward/reverse spine. So the genuine padded line can be encoded at 36 cells, and made stable under the line-squaring test, but **not with its literal Hamiltonian spine stored on the same diagonal**.

Arithmetic has another 6-on-36 mechanism: 36=4·9 has unit group C2×C6, so its universal unit-power period is 6 by CRT (the six units modulo 9 are generated by 2). This is a separate residue clock, not the C2 sign transport on double metagraph nodes. The determinant formula says exactly what a 4·9 factorization could mean in the signed-carrier geometry: one negative cycle and a nine-point connected tree, not a six-point tree.

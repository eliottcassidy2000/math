# Why three rainbow pentagons can never have two fills on the 31-clock

The [exact three-clock census](https://github.com/eliottcassidy2000/math/blob/f7237b4c5ef0b01a5df60b68425adf4e660069c3/research/tournament-31-three-mersenne-leaves-exact-steiner-completion.md) established uniqueness in its full search. Here uniqueness alone reduces, by graph structure, to 24 initial orders and 12 short residue tests. No search over the 744³ triples of leaves is necessary.

## The only possible ambiguity is an augmented octahedron

Cancel all common triangles in two distinct decompositions of the union of three edge-disjoint pentagons. The remaining trade has equal volume t≤5 on both sides. Each vertex of its support lies in at least two triangles of each side: if it lay in one, its two incident edges would force the very same triangle on both sides. Thus this simple support graph has even degrees at least four, 3t edges, and at most floor(3t/2) vertices. This excludes t≤3 and forces the t=4 support to be the 4-regular six-vertex octahedral graph K₂,₂,₂.

For t=5 only seven vertices are possible (six vertices can each have degree at most four). The degree sequence must then be (6,4,4,4,4,4,4). At the degree-six vertex, each decomposition uses a perfect matching on the other six. The other two triangles therefore partition those six vertices into two triples, since deleting the vertex and its matching leaves degree two everywhere. The graph induced on those six vertices is cubic, and such a graph cannot have two distinct partitions into two triangles: a triangle split by the second partition has a singleton in one part, which would need two neighbors outside its old triangle despite having only one. The two decompositions would have a common triangle, contrary to cancellation. There is no volume-five trade.

For t=4 the full graph is the octahedron plus the one common triangle. That triangle must meet the octahedral vertices in exactly two sites. If it meets zero or one, the degree-two vertices outside the octahedron force its three edges all to have one color, impossible in a monochromatic pentagon. If it meets all three, it would require a triangle of missing octahedral edges, but those edges form a matching. So the common triangle joins an opposite pair 0,1 and has one outside vertex 6. Label the other opposite pairs (2,3),(4,5).

The two edges at 6 have one color. Completing that pentagon requires a length-three path between 0 and 1 through one site of each other pair. Relabel those pairs to fix the cycle (0,5,3,1,6). The color using edge 01 can return from 1 to 0 only via (2,4,3) or (5,2,4) as its three internal vertices; this follows by listing the two paths after removing the five fixed edges. The automorphism (0 1)(2 4)(3 5) preserves the cycle through 6 and swaps those choices. Up to relabeling and permuting colors, the only candidate is thus

    A = (0,1,2,4,3),  B = (0,2,5,1,4),  C = (0,5,3,1,6).

The octahedron in the argument is exactly the face checkerboard: the two Pasch fills partition its faces by parity of choosing one vertex from each opposite pair. Adding the triangle joins one opposite pair without changing that abstract trade. It is the distance labels, not the abstract availability of a Pasch move, that will prevent it here.

## A short residue certificate at 31

The seven symbols in A,B,C are abstract slots. Affinely normalize the actual coordinates of slots 0 and 1 to 0 and 1. The clock of A is then the one with positive steps H={1,2,4,8,16}, since its first directed step is +1. Its four remaining directed differences run through the 24 permutations of (2,4,8,16). Each choice assigns labels to slots 2,4,3 by taking partial sums.

In B the directed edges 0→2, 1→4, 4→0 are already determined. For all three to lie in one other unoriented clock, the only surviving rows are below. Test the two missing directed edges of B by requiring the whole directed difference multiset to be either aH or −aH for the indicated a. The last column gives the successive first three directed steps of C for each resulting value of slot 5.

| A tail | B representative a | slot 5 values | initial C steps |
|---|---:|---|---|
| 2,4,8,16 | 3 | 20 | (20,26,17) |
| 2,4,16,8 | 3 | 15; 20 | (15,8,9); (20,3,9) |
| 4,16,2,8 | 5 | 14 | (14,9,9) |
| 4,16,8,2 | 5 | 14; 23 | (14,15,3); (23,6,3) |
| 8,2,4,16 | 5 | 14; 27 | (14,1,17); (27,19,17) |
| 8,2,16,4 | 5 | 14 | (14,13,5) |
| 16,8,2,4 | 3 | 20; 29 | (20,7,5); (29,29,5) |
| 16,8,4,2 | 3 | 20 | (20,9,3) |

For hand verification of the table, compute labels (x₂,x₄,x₃)=(1+p₁,1+p₁+p₂,1+p₁+p₂+p₃). Look up (x₂,x₄−1,−x₄) in the two signed step sets modulo 31. The missing two directed steps of B are (x₅−x₂,1−x₅); try the two remaining increments in both orders. The three C steps are then (x₅,x₃−x₅,1−x₃). In all 12 cases those are not three distinct elements of either signed step set of the remaining clock. This rules out the augmented Pasch configuration before one has to assign slot 6.

The result certifies **at most one** completion, not existence for any particular choice or the total number of compatible choices. It separates the abstract octahedral ambiguity from its arithmetic obstruction, as the project's [marked square-sum frontier](https://github.com/eliottcassidy2000/math/commit/9d7c5144677146f310cc678e62f615ac652d3b5f) separates endpoint contact from a feasible internal path, and the [signed seam checksum](https://github.com/eliottcassidy2000/math/blob/c7decf3464ce5ffd8872e460e19bc514b30d1676/research/hardy-mersenne-four-fault-positional-check-exact-modulus.md) distinguishes physical position from aggregate distance class. No global arithmetic descent is asserted.

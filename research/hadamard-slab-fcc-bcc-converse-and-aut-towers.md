# One diagonal slab, a dual lattice pair, and two different converse towers

Use the [FCC/BCC parity dictionary](./hadamard-cubic-parity-solids-tournament-balanced-fibres.md), the [3-to-5 Platonic polarity comparison](../05-knowledge/results/three_to_five_duality_berggren_platonic_petersen_faces_20261208.md), and the [two pentagonal cube-panel symmetries](./hadamard-moore-27-125-affine-square-to-twisted-lift.md). The layers, the Platonic duality involution, and ordinary group automorphism iteration are different operations. The following connects them with marked maps.

## The slab produces the two dual lattices, not their Voronoi solids

With m lattice sites per side of the cube, put both bounding layers into the middle \(m-1\le x+y+z\le2(m-1)\). The sites strictly below the first layer count \(\binom{m+1}3\), and central reflection gives the same count above the last layer. This gives the exact Pollock identity
\[
 m^3 = O_m + 2T_{m-1},\qquad O_m=(2m^3+m)/3.
\]
The two caps are right tetrahedra related by reflection. The continuous middle is combinatorially octahedral, **not a Euclidean regular octahedron**: its edges have two lengths.

Center and scale the cube to \([-1,1]^3\). Its middle slab is \(|x_1+x_2+x_3|\le1\). Its six vertices are the three columns of \(V=J_3-2I\) and their negatives. Hence it is \(V\) applied to the standard cross-polytope, with Gram \(V^\top V=4I-J_3\). The new vertex basis generates exactly
\[
 V\mathbb Z^3=\{(a,b,c):a\equiv b\equiv c\bmod2\}=2D_3^*,\qquad
 (V\mathbb Z^3)^*=V^{-T}\mathbb Z^3=\tfrac12D_3,
\]
where \(D_3\) is the even-sum FCC lattice. Indeed \(V\) has determinant 4 and the same-parity sublattice has index 4; \(V^{-1}=(J_3-I)/2\). Thus the exact objects behind the truncated octahedron and rhombic dodecahedron are forced by the **marked slab basis and its dual basis**. Those two solids are the respective Voronoi cells after scaling, not the slab and its polar. In fact the polar of this slab is the parallelotope \(V^{-T}[-1,1]^3\).

Every linear symmetry of the centered slab sends its three opposing axes to signed permutations. Preserving the off-diagonal Gram entries −1 forces all three signs to agree. Hence its actual Euclidean group is \(S_3\times C_2\): coordinate permutations preserve each cap, and the central inversion \(\iota\) swaps them. The whole cube has \(S_4\times C_2\); forgetting the named diagonal adds the permutation of the four body diagonals. Abstractly those two groups are each isomorphic to their ordinary Aut (the nontrivial homomorphism to the central \(C_2\) gives the central twist), but neither is complete: the canonical inner map kills the inversion. This already separates abstract Aut fixed points from marked tower fixed points.

## A literal 3-to-5 tournament refinement

For \(k=0,\dots,2a\), put the oriented triangle \(C_3\) between k source-chain vertices and \(2a-k\) sink-chain vertices in an ordered sum. Its SCC order intrinsically sees k. Converse sends k to \(2a-k\). At \(a=1\) the three classes have profile one fixed plus one pair. Add one source and one sink to get \(a=2\): the old three embed as the three inner positions, the central slot remains central, and the two outer positions make a new pair. Equivalently collapse the two positions on each side to recover the original three-place register. This realizes the polarity profile of the Platonic five \((1+2+2)\) without pretending that a tournament is the solid or that the embedding produces all tournaments of order seven.

Ordinary automorphisms of every member are \(C_3\), because the singletons are ordered and only the triangle rotates. At the central position the **signed** automorphism group (permutations preserving or reversing all arcs) is \(S_3\): the polarity reverses the singleton chain and acts on the triangle by a reflection that conjugates its rotation to the inverse. An off-center member has no reversing relabeling to itself; its converse lives at the other marked slot. Thus the underlying Aut alone forgets which marked slot is fixed.

## The two cap exchanges induce different towers on seven vertices

Let \(\rho\) cyclically permute the three geometric coordinates and \(\sigma\) interchange two of them. The cap exchanges \(\iota\) and \(\sigma\iota\) give the same permutation of the two caps and both preserve the slab, but one commutes with \(\rho\) and the other inverts it. They generate \(C_6\) and \(S_3\), respectively, together with \(\rho\). Both possibilities are realized by signed seven-vertex tournaments with the *same* ordinary automorphism group \(C_3\):

* The central ordered-sum tournament above realizes \(S_3\).
* For \(C_6\), take two triples \(A_i,B_i\) indexed modulo three with opposite cyclic orientations. Put \(A_i\to B_j\) iff \(i\ne j\). Add a vertex \(o\) with \(A\to o\to B\). The three vertex types have outdegrees 4,2,3, respectively. Preserving arcs thus preserves each type, and the diagonal missing arcs force the same rotation on both triples. Swapping \(A_i\leftrightarrow B_i\) and fixing \(o\) reverses every arc and commutes with that simultaneous rotation. This proves the signed group is \(C_6\).

Consequently the signed ordinary-Aut iterates are \(S_3\to S_3\) (complete, via the natural inner map) and \(C_6\to C_2\to 1\). This is an exact analogue of keeping or forgetting the marked cap exchange. Moreover it cannot be done by merely choosing two reversing involutions in *one* finite tournament: its ordinary automorphism group has odd order, as an involution would reverse the arc between any transposed pair. Thus the Sylow 2 subgroups of the signed group have order two, and any two reversing involutions are conjugate. The two transport types have to reside in different marked models, not in two names for the same converse.

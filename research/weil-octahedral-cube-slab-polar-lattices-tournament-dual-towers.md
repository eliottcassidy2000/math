# A cube slab, two lattice bases, and a marked three-to-five duality

The reflection of a cube cut, polarity of a solid, and converse of a tournament are distinct involutions. Here are exact bridges that retain the marks, and two points where forgetting the marks changes the answer.

## 1. The cut turns the cubic basis into a BCC basis; its polar gives FCC

On \([0,n-1]^3\cap\mathbb Z^3\), separate the points with sum at most \(n-2\), between \(n-1\) and \(2n-2\), and at least \(2n-1\). Kubical inversion \(x\mapsto(n-1)\mathbf1-x\) exchanges the two tetrahedral caps. Each has \(\binom{n+1}{3}=T_{n-1}\) points by stars and bars; the central slab has \((2n^3+n)/3=O_n\). This gives \(n^3=O_n+2T_{n-1}\) as a marked disjoint decomposition, including the boundary allocation. In the continuous cube \([-1,1]^3\), the corresponding central solid is the section \(|x_1+x_2+x_3|\le1\). It has six vertices \(\pm v_i\), where \(v_i=\mathbf1-2e_i\); it is combinatorially octahedral, not a regular octahedron. The inversion exchanging its caps is central inversion, not a claim that the body-diagonal perpendicular plane is a mirror of the cube.

Let \(J\) denote the \(3\)-by-\(3\) all-ones matrix. The three columns of \(V=J-2I\) are the \(v_i\). They generate the body-centered cubic lattice \(B=\{x\in\mathbb Z^3:x_1\equiv x_2\equiv x_3\bmod2\}\): they lie there and \(\det V=4=[\mathbb Z^3:B]\). The twice-dual basis is \(W=J-I=2V^{-T}\). Its columns generate the face-centered cubic lattice \(F=\{x\in\mathbb Z^3:\sum_i x_i\equiv0\bmod2\}\), by inclusion and \(\det W=2\). In particular
\[
 \langle v_i,w_j\rangle=2\delta_{ij},\qquad
 \big(\operatorname{conv}\{\pm v_i\}\big)^\circ=V^{-T}[-1,1]^3 .
\]
So the slab axes and its scaled polar cube axes *produce* the two lattices of the [archived cubic parity dictionary](https://github.com/eliottcassidy2000/math/blob/main/research/weil-cubic-parity-voronoi-petersen-and-tournament-deletion.md). Their separate Euclidean Voronoi cells are the truncated octahedron and rhombic dodecahedron, respectively; neither statement calls the slab itself a Voronoi cell of that shape. The starting lattice \(\mathbb Z^3\) has cubical Voronoi cell. The site/lattice distinction is exactly the one in the [older three-score-solid chart](https://github.com/eliottcassidy2000/math/blob/main/research/nemenyi-tournament-score-parity-three-plus-one-cubic-lattices.md).

## 2. A literal equivariant map on four-tournament score fibres

Keep one tournament vertex named 0, and put \(x_i=s_0+s_i-3\) for \(i=1,2,3\), where the \(s_i\) are outdegrees. Permuting the three unmarked vertices permutes the coordinates; converse negates them. This is \(G=S_3\times C_2\).

The old four-tournament score atlas has the strong shell \(\{\pm e_i\}\) and the directed-triangle-plus-apex shell \(\{(\pm1,\pm1,\pm1)\}\). The slab slice deletes exactly the two diagonal corners of the latter. Thus \(V\) carries the strong score octahedron onto the six retained cube scores and commutes with the \(G\)-action. This is not just a matching of cardinalities. It lifts to **exactly four** \(G\)-equivariant maps on labeled boards over this score map, each two-to-one:

* Over \(e_1\) there are four strong boards; over \(V e_1=(-1,1,1)\) there are two apex boards. These are the named score-fibre counts in the atlas; the former also follows from 24 strong boards and the transitive action on six positions.
* Their common score stabilizer in \(G\) is the transposition of the other two coordinates. It acts freely on both board fibres, since it is a nontrivial involution of vertex labels and cannot fix a tournament. Thus the two source pairs can each map equivariantly to the one target pair in two ways.
* Extending by the transitive \(G\)-action gives exactly four lifts. No lift is selected canonically by the score data alone, and none is asserted to preserve the full arc-flip graph or ordinary tournament automorphism group.

This is a concrete cost of forgetting the orientation inside the triangle, rather than equating the two score polyhedra.

## 3. Three orbits, five oriented objects, and what Aut retains

For the five Platonic types, polar duality gives the involution profile \((1,2,2)\): the tetrahedron is the fixed type; cube/octahedron and dodecahedron/icosahedron form the two pairs. This is not the three-piece cut profile: its slab is fixed under **cap exchange**, not self-polar. But the five-type profile has a literal converse-stable **six-vertex tournament** realization. Write \(L_j\) for a transitive \(j\)-vertex word and \(R_j\) for the odd cyclic rotor, and use \(\to\) for ordinal sum (all arcs from left block to right block). Select
\[
 L_6;\qquad R_3\to L_3,\ L_3\to R_3;\qquad
 R_5\to L_1,\ L_1\to R_5 .
\]
The SCC sequence is intrinsic and ordered. Each rotor is self-converse by reflection of its cyclic address, so converse fixes the first type and exchanges the two displayed pairs. All five are distinct because their ordered SCC sequences differ. This is a chosen five-type family, not a count of all six-vertex tournaments.

The ordinary automorphism groups of the groups of types are respectively \(1,C_3,C_5\). The rotors have their cyclic translations; a root-fixing automorphism of \(R_5\) must fix both out-neighbours and both in-neighbours separately, since each pair has an oriented edge. An automorphism of an ordinal sum cannot exchange its ordered SCCs. Thus passage to the group forgets which direction each pair had, but the ordinary Aut tower still distinguishes the two rotor sizes:
\[
 C_3\ \longmapsto\ C_2\ \longmapsto\ 1,\qquad
 C_5\ \longmapsto\ C_4\ \longmapsto\ C_2\ \longmapsto\ 1 .
\]
The fixed transitive type stays trivial.

The *geometric* slab has a different tower behavior. Its Euclidean symmetry group is \(S_3\times C_2\): a symmetry permutes the three opposite vertex pairs, and because distinct \(v_i\) have dot product \(-1\), the signs must change uniformly. The central \(C_2\) exchanges the caps. Every automorphism of this group has the form
\[
 (\sigma,e)\longmapsto(g\sigma g^{-1},\,e+\eta\,\operatorname{sgn}_2(\sigma)),
 \qquad g\in S_3,\quad\eta\in\{0,1\}.
\]
Indeed its center is characteristic, the quotient \(S_3\) has only inner automorphisms, and the residual homomorphism to \(C_2\) is either trivial or parity. Thus the ordinary Aut rung is again abstractly \(S_3\times C_2\). But the canonical conjugation map kills the original cap exchange. The new central generator is the sign shear, taking an odd permutation to that permutation times cap inversion. It is **not** induced by a linear symmetry on the physical slab: a transposition on the three axes has trace \(1\), while its cap-inverted version has trace \(-1\). The same abstract group recurring does not mean the old geometric involution survived to the next rung.

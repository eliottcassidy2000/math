# Two marked pairs, a quintic resolvent, and six possible arithmetic layers

This advances the [two-duad bypass experiment](disjoint_duad_square_six_vertex_bypass_20261208.md), the [golden quintic and its affine packet](golden_quintic_recursive_colors_20261203/README.md), the [degree-ten Petersen pair resolvent](planar_quintic_s5_petersen_resolvent_20261019.md), and the [older 15 half-turns dictionary](../../07-reflections/the-icosahedral-fifteen-s6.md).

## A collision-free resolvent for two pairs and an outside root

For an irreducible quintic over a characteristic-zero field \(K\), denote its roots \(x_0,\ldots,x_4\). A marking \(j\mid ab\mid cd\) singles out one root and divides the other four into unordered duads, also unordered as a pair of duads. For an indeterminate \(t\), form
\[
R(Y,t)=\prod_{j\mid ab\mid cd}
 \left[Y-x_j-t(x_ax_b+x_cx_d)\right].
\]
The 15 roots are distinct over \(K(t)\): different singletons differ in their constant terms, and on one singleton the difference of two quadratic readings is a product of two nonzero root differences. Thus irreducible factor degrees are *exactly* orbit sizes, not a heuristic from computed coincidences. Specializing \(t\) can introduce collisions, which is why it is retained.

**Criterion.** \(R\) is reducible over \(K(t)\) iff the quintic is solvable by radicals. More precisely the possible splits are \(5+5+5,\ 5+10,\ 15\). Proof: the transitive Galois group contains a 5-cycle, so label the roots cyclically by \(\mathbb F_5\). Its translation subgroup acts freely on these markings. If \(R\) is reducible, there is a size-five orbit, one of the three translation layers. At each \(j\), they are:

- the midpoint matching \((j-1,j+1)\mid(j-2,j+2)\), using one pentagon edge and one diagonal;
- the two pairs of edge-distance 1 in the pentagon with \(j\) removed;
- the two pairs of edge-distance 2 in that same complement.

The stabilizer of the midpoint layer in \(S_5\) is exactly \(F_{20}=\mathrm{AGL}_1(\mathbb F_5)\): preserving it preserves the midpoint of every pair, and in characteristic five that forces an affine map. The stabilizers of the other layers are both \(D_5\), as their edges across all five positions are respectively the perimeter and diagonal pentagons. Both groups are solvable. Conversely, a solvable transitive group of prime degree embeds into the affine group: a minimal nontrivial normal subgroup is abelian, hence transitive by prime degree and regular by abelianness and faithfulness; it therefore has order five. An affine subgroup lies in the stabilizer of the midpoint layer. If its multiplier group has no element of order four, it preserves the other two layers separately; otherwise it swaps them and gives \(5+10\). The remaining case is irreducible degree 15. This makes the earlier abstract packet criterion into an explicit polynomial test.

For the golden quintic \(D_5(X)-3=X^5-5X^3+5X-3\), take \(x_j=u_j+u_j^{-1}\), \(u_j=\zeta_5^j r,\ r^5=\varphi^2\). The marked midpoint reading is particularly simple:
\[
x_{j-1}x_{j+1}+x_{j-2}x_{j+2}=2x_j^2-5.
\]
Expanding each product gives \(u_j^2+u_j^{-2}\) plus a root-of-unity pair sum, and the combined pair sum is \(-1\). Thus the distinguished degree-five factor is
\[
\prod_j\left[Y-x_j-t(2x_j^2-5)\right].
\]
Over \(\mathbb Q\) the other ten form one orbit, agreeing with the inherited \(F_{20}\) group. An independent check: the quintic mod 11 has no roots, and \(X^{11^5}\equiv X\) mod the quintic (the coefficient vectors low-to-high after the five Frobenius steps are (5,8,1,0,8), (2,0,7,0,1), (9,3,4,0,10), (6,10,10,0,3), (0,1,0,0,0)). So it is irreducible. In the auxiliary splitting field \(\mathbb Q(r,\zeta_5)\) an extension of \(\zeta_5\mapsto\zeta_5^2\) inverts \(\varphi^2\), and acts on the five \(x_j\) with multiplier \(-2\) of order four. Over \(\mathbb Q(\sqrt5)\) only multipliers \(\pm1\) remain and the factors split \(5+5+5\).

## Six globally compatible mark layers and the Platonic icosahedron

A marking is also the double transposition \((ab)(cd)\), and hence corresponds to an unoriented icosahedral half-turn axis in the classical \(A_5\) action (the axis passes through a pair of opposite edge midpoints). \(A_5\) is transitive on all 15 such axes, with centralizer \(V_4\). The geometric and Galois actions are an exact permutation dictionary, not a claim that an arbitrary quintic's roots are spatial vertices. Compare [Klein's original treatment](https://archive.org/details/cu31924059413439).

There are **six** distinct midpoint layers across all choices of the cyclic coordinate. Indeed each corresponds to one Sylow-five subgroup of \(A_5\): the layer is invariant under its normalizer (order 10 in \(A_5\)), and its full stabilizer is \(F_{20}\), which has a unique normal subgroup of order five. This produces a useful second incidence system. \(A_5\) is doubly transitive on the six subgroups: a fixed subgroup of order five acts transitively on the other five, since if it fixes another, it lies in that other's order-ten normalizer and must be its unique Sylow-five subgroup. Every layer contains five marks, each mark lies in exactly two, and double transitivity makes every pair of layers meet in exactly one mark. Hence the 15 marks are the **edges of \(K_6\) on the six layers**. For each singleton label its three pairings are a perfect matching of this \(K_6\) (each layer supplies exactly one); all five singleton labels give a one-factorization. The golden group selects one entire layer, whereas the full icosahedral group moves all six. This supplements, rather than replaces, the older ten pair vertices and 15 edge/half-turn description.

The exact tournament parallel is the 15-coordinate index set, not identical algebraic data. A marked rooted five-board gives three probes per possible outside vertex; a six-board can have more than one outside vertex. On the previous six-board with wrap \(5\to0\), keep local vertices \(\{0,1,3,4\}\): the three pairings \(01\mid34,\ 03\mid14,\ 04\mid13\) give path mixed responses \(0,-2,0\). The response singles out the second pairing only if the outside bypasses through \(1\to5\to0\) are retained. In the quintic, retaining the singleton and the matching similarly permits asking whether the *same* pairing layer is respected under every root permutation. One local marked pairing or its count does not certify global solvability.

## The fifth-to-sixth Fermat shift is a different kind of impossibility

The [archived path-clock/F5 factor result](fermat5_tournament_factor_and_affine_break_20261208.md) already proves the switch in rooted affine symmetry and supplies physical paths for both factors. With \(F_n=2^{2^n}+1\), the fifth number \(F_4=65537\) is prime; the sixth \(F_5=641\cdot6700417\) is composite, not a sixth Fermat prime. In both cases every nonzero cyclic address has the full doubling period \(2^{n+1}\), because \(2^{2^n}=-1\) modulo every proper nonunit address's additive order too. Neither the seam path count nor the binary return detects failure. Instead:

- At \(F_4\) there are no nontrivial translation blocks and the unit group is \(C_{2^{16}}\); the real cyclotomic group is \(C_{2^{15}}\).
- At \(F_5\) the CRT gives two nontrivial translation block systems (641 by 6700417). The unit group is \(C_{640}\times C_{6700416}\). Its real cyclotomic quotient by diagonal negation is \(C_{128}\times C_{64}\times C_{261735}\), since \(640=128\cdot5\) and \(6700416=128\cdot3\cdot17449\). The odd factor \(261735=3\cdot5\cdot17449\) obstructs any tower of quadratic circle constructions. The maximal constructible subfield of this real field has degree \(8192\) over \(\mathbb Q\): it is the fixed field of the odd factor. Compare [Wantzel's constructibility criterion](https://www.numdam.org/item/JMPA_1837_1_2__366_0/).
- \(F_5\) remains solvable by radicals: its obstruction is **odd abelian motion**, not a nonsolvable simple group. A quintic with \(A_5\) or \(S_5\), in contrast, cannot be solved by radicals. The golden quintic lies in between: solvable by radicals, not quadratically constructible, since the root degree is five. None of these failures is a missing Hamilton path total.

## From planar tilings to a spherical obstruction

For regular \(r\)-gons with \(s\) meeting at a vertex, the flat face angle gives angle defect \(2\pi-s(r-2)\pi/r\); equivalently use the reflection triangle \((2,r,s)\). The three Euclidean equalities are \((r,s)=(3,6),(4,4),(6,3)\). Integrating strictly positive defect on a regular sphere means \(1/r+1/s>1/2\), giving exactly \((3,3),(3,4),(4,3),(3,5),(5,3)\), with total defect \(4\pi\). The triangular lattice leads to the three triangular-faced choices by reducing valence; square faces drop from four to three neighbors; the hexagonal branch reduces the number of sides from six to five at valence three (the dodecahedron, dual to the icosahedron). There is no convex Platonic sphere made purely of hexagons. These are changes of incidence, not a continuous bending of the same flat tiling.

The strongest exact bridge is \((2,3,6)\) being flat while \((2,3,5)\) is the icosahedral spherical triangle. Its orientation-preserving group is \(A_5\), precisely the group that erases the preferred matching layer in the nonsolvable quintic case. Tetrahedral and cubical/octahedral rotation groups \(A_4,S_4\) are solvable. The Fermat failure is not of this Coxeter/monodromy type: it is failure of a 2-group, not failure of solvability. Thus the three tests are genuinely distinct: **positive defect for spherical closure, a preferred matching layer for radical solvability, and no odd Galois part for quadratic constructibility**.

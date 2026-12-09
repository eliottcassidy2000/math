# The tournament cube splits into a tetrahedron and four affine halves

This revisits the March [simplex-in-cuboid computation](simplex_cuboid_packing.out), the September [exact dissection and two four-cycles](prime_shells_20260921_dissections.md), the [four-vertex cubic probe](four_vertex_cubic_returns_and_even_tetrahedron_20261209.md), and the [Chair44 contact atlas](chair44_ford_contact_involutions_20261208/README.md). The new point is a forced *marked refinement* with an exact two-type substitution and a Dehn eigenvector, not an aperiodicity claim.

## 1. Two different meanings of “half”

In the unit square take the triangle with vertices \((0,0),(1,0),(1/2,1)\). Cut it down its altitude. Both pieces and both outside ears are congruent right triangles of legs \(1,1/2\). If the center must be equilateral, the same marked construction is in a rectangle of height/width \(\sqrt3/2\), not a square; see the earlier rigid obstruction.

In the unit cube the four even vertices \(000,011,101,110\) form a regular tetrahedron \(T\); remove the four odd corners by the planes through their three nearest even vertices. There are four congruent orthogonal corner tetrahedra \(U\), with volumes \(1/6\), and \(T\) has volume \(1/3\). Each \(U\) and \(T\) share a face; above that face the corner's apex is on the opposite side and at exactly half the altitude. Indeed at odd corner \(111\) the separating plane is \(x+y+z=2\), and the even apex not in that plane is \(000\). The map taking \(T\) onto this \(U\) fixes the face and multiplies its signed normal coordinate by \(-1/2\). Thus the four halves are **affine halves**, not two types of rigid halves. The incidence and volume ratios transfer to arbitrary cuboids by a diagonal affine transformation; the cube's metric and angle computation do not transfer by that argument.

In fact no finite rigid dissection can turn \(T\) into two copies of \(U\). Let \(\alpha=\arccos(1/3)\) be the regular tetrahedron's dihedral angle, and \(\beta=\arccos(1/\sqrt3)\) the dihedral angle of the corner at a sloping-base edge. The other edges of \(U\) have angle \(\pi/2\). Hence \(\alpha+2\beta=\pi\) and in the [Dehn invariant](https://www.math.ucla.edu/~pak/geompol8.pdf) group
\[
 D(T)=6\sqrt2\otimes[\alpha],\qquad
 D(U)=3\sqrt2\otimes[\beta],\qquad D(T)=-4D(U)\ne0 .
\]
Here \(\alpha/\pi\) cannot be rational: \(2\cos\alpha=2/3\) would be a rational algebraic integer. The single nonzero pure tensor is nonzero over \(\mathbb Q\). Additivity gives \(D(T)+4D(U)=0\), as required by the cube, but \(D(T)-2D(U)=-6D(U)\ne0\). Equality of volume and even a genuine packing do not license a replacement by two rigid pieces. This is a literal geometric instance of the archive's [equal-count versus equal-decomposition distinction](equidecomposability_dehn_tournament_s599v.out).

## 2. Chair-style check: one child checkerboard actually refines the parent

Split the unit cube into eight half-edge cubes; work in doubled integer coordinates. In each child choose either parity of its eight local corners to define its central tetrahedron. Each square face is triangulated by the diagonal joining the two central vertices it contains. Neighboring children have the same diagonal if and only if their local parity choices differ across the shared face: the normal-coordinate bit reads 1 on one side and 0 on the other. Thus exactly **two** checkerboard choices match the child faces.

Only **one** is a refinement of the old marked decomposition: choose the central vertices of every child to have *even global doubled-coordinate sum*. In the doubled grid each parent corner is at \(u\in\{0,2\}^3\), and each old interface has \(\|y-u\|_1=2\). This is a linear plane on the whole cube. Its value at a lattice vertex has the parity of the vertex's coordinate sum. On a child central tetrahedron the values are even and span at most two. On a child corner tetrahedron the apex gives an odd value and its neighbors give the adjacent even values at distance one. In neither case can a child tetrahedron have vertices strictly on both sides of the old value 2. The other checkerboard puts a central tetrahedron across each old cut in the child incident to the corresponding parent corner, since it selects both distance-1 and distance-3 vertices there.

This is the distinction from [Chair44](https://arxiv.org/abs/2609.19214) that matters here: matching neighboring silhouettes or diagonals is weaker than preserving the marked parent interface. It is an explicit contact rule for this packing, not a map to the Chair44 contact types or a proof of aperiodicity. Ignoring the hierarchy gives periodic continuations by translating the triangulated cube with period two in tile units. The earlier [marked cusp splice](chair_marked_cusp_splice_20261205/README.md) and [Ford contact control](chair44_ford_contact_involutions_20261208/README.md) use the same distinction between an unmarked match and a compatible re-gluing.

## 3. The two-type substitution has volume and Dehn eigenvectors

Write \(T',U'\) for half-edge copies. An old corner \(U\) contains \(1T'+6U'\): the child cube incident to its apex contributes \(1T'+3U'\); its three inward face-neighbors contribute one \(U'\) each; others have no interior under that corner cut. The remaining child pieces give \(T\to4T'+8U'\). Thus with parent rows the substitution matrix is
\[
 M=\begin{pmatrix}4&8\\1&6\end{pmatrix},\qquad
 M(2,1)^{\mathsf T}=8(2,1)^{\mathsf T},\qquad
 M(-4,1)^{\mathsf T}=2(-4,1)^{\mathsf T}.
\]
Volume scales cubically, and the Dehn invariant scales linearly with edge length. In fact these counts are forced by the two invariants even without the placement proof: if a parent \(T\) is dissected into \(xT'+yU'\), the equations are \(2x+y=16\) and \(-4x+y=-8\); for parent \(U\) the right sides are 8 and 2. The geometry supplies simultaneous realizability and preserved contacts, which the scalar equations alone do not supply.

## 4. What the actual tournament cube remembers

Anchor \(000\) at the transitive tournament with the fixed spine, and use the three chord-flip bits as coordinates. The even tetrahedron is now a concrete layer of four presentations. Every odd cube vertex touches exactly the three even vertices on one face, missing only its antipode. Thus the cube's edges are **literally the vertex–face incidence graph of a tetrahedron**, and each of the four geometric corner wings is attached along the face marked by its odd presentation. The parity-preserving cube symmetry acts as the full \(S_4\) on even vertices (it is \(V_4\rtimes S_3\)); that is a symmetry of addresses and incidence, not a claim that every such relabeling preserves tournament path counts.

The Hamiltonian count multisets on the two layers are
\[
 \mathrm{even}: (1,5,5,5),\qquad
 \mathrm{odd}: (3,3,5,5).
\]
These are the eight presentations of the [cubic witness](four_vertex_cubic_returns_and_even_tetrahedron_20261209.md), re-anchored by an even translation. The first totals agree, but for any scalar test \(F\),
\[
\sum_{\rm even}F(H)-\sum_{\rm odd}F(H)=F(1)-2F(3)+F(5).
\]
Thus the two layers differ by replacing \(3,3\) with \(1,5\): any strictly convex read detects the difference. In particular their squared counts differ by \(8\), even though their linear cubic contrast is zero. The odd layer distinguishes the cyclic-three source and sink presentations at height 3; only the even layer contains the transitive presentation. No unmarked ranking or total path count captures this.

There is an exact charge dictionary, not just an analogy: divide \(D(T)\) equally among its four named even vertices and place \(D(U)\) at each named odd wing. The even charge is \(-D(U)\) per address and the odd is \(+D(U)\). Testing the marked charge against \(F(H)\) is exactly the negative triple Walsh contrast \( -D(U)\,[F(1)-2F(3)+F(5)]\). It is zero for \(F(H)=H\) but \(-8D(U)\) for \(F(H)=H^2\). This is a specified marked pairing, not an intrinsic Dehn invariant of a tournament.

In dimension four the same even-vertex core has eight vertices and is a regular cross-polytope (16-cell), not a four-simplex; the corner fractions cease to be halves. The exact face-address coincidence in this note is specific to the three free chords of a four-vertex board.

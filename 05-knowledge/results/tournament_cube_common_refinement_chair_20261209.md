# The two tournament cube packings share a 24-piece dissection and a dyadic marked refinement

**PROVED:** an exact common refinement of the two parity tetrahedralizations in a cuboid, a minimal 24-piece tetrahedral version, its canonical 40-piece dyadic refinement, and a pointwise interpolation invariant on the common octahedron. This is not an aperiodicity statement.

**Inheritance.** The direct parent [tournament cube scissors note](tournament_cube_scissors_20261209/README.md) already gives the square with actual reflected halves, the five-piece cube with four *volume* halves, the two integration formulas, and the route-preserving parity bijection. The [old simplex-cuboid packing](https://github.com/eliottcassidy2000/math/commit/b6bff749b1), the [Pythagorean corner obstruction](dehn_corner_packing_leech_zero_sections_20261201/README.md) and [scissors side-channel](https://github.com/eliottcassidy2000/math/commit/7258a75a46) distinguish volume from marked geometry. The [Chair-marked splice](chair_marked_cusp_splice_20261205/README.md) and [Chair44 inverse-contact ledger](chair44_ford_contact_involutions_20261208/README.md) insist on actual parent incidence, not an unmarked coincidence of refinement counts. The [quartet-cubic carrier](four_vertex_prime_stencil_and_signed_cycle_20261209/README.md) supplies the example whose scalar and endpoint channels differ.

## 1. Overlay both parent packings rather than choosing one

In normalized box coordinates, let \(S_+\) and \(S_-\) be the even and odd central tetrahedra. The corner tetrahedron \(K_b\) is \(\|x-b\|_1\le1\) inside the cube for a vertex \(b\). Each packing consists of its central tetrahedron and the four corner tetrahedra of the opposite parity. Put \(z=x-(1/2,1/2,1/2)\). Their common central cell is exactly the octahedron
\[
 O=S_+\cap S_-=\{\|z\|_1\le1/2\}.
\]
Indeed the four supporting planes of the even tetrahedron and the four of the odd tetrahedron impose all eight signed inequalities for this norm. The other positive-volume intersections are:
- **Eight half-scale regular-shape tips:** at each cube vertex \(b\), its containing central tetrahedron intersects \(K_b\) in its copy scaled by \(1/2\) about \(b\). At \(000\) these are the origin and \((0,1/2,1/2),(1/2,0,1/2),(1/2,1/2,0)\). Each has volume \(1/24\) of the box.
- **Twelve edge tetrahedra:** \(K_b\cap K_{b'}\) for opposite-parity cube neighbors. For the edge from \(000\) to \(100\), the cell is \(y+z\le\min(x,1-x)\) in the cube (here \(z\) denotes the third scalar coordinate). Its vertices are \(000,100,(1/2,1/2,0),(1/2,0,1/2)\), volume \(1/24\). If opposite-parity corners are not neighbors, their \(L^1\) distance is 3 and their corner pieces do not meet.

The octahedron has box-volume fraction \(1/6\). Choose one of its three long diagonals; it splits into four edge tetrahedra of the corresponding axis type, of volume \(1/24\) each. Thus a face-to-face **24-piece common tetrahedral refinement** has eight small central-shape tetrahedra and sixteen edge tetrahedra, all equal-volume. It is minimal among tetrahedral refinements subordinate to both parents: the twenty outer cells each need at least one, and any tetrahedron inside the octahedron has at most one quarter of its volume. For the latter, maximize absolute determinant one vertex at a time over the six octahedral vertices; four distinct octahedral vertices contain an opposite pair, and the determinant bound or the axis calculation gives at most \(1/24\) box volume. This holds with or without added vertices. Diagonal scaling transfers the proof to rectangular cuboids. In the cube the sixteen edge tetrahedra are congruent; in a cuboid, axis types need not be congruent.

## 2. The canonical dyadic refinement, and the Chair-like mark

Every edge tetrahedron splits at the midpoint plane of its long edge into two congruent half-scale corner tetrahedra. In the octahedron this extra cut gives precisely its eight coordinate octants, irrespective of which long diagonal was chosen. For each outer edge tetrahedron it splits it at its box-edge midpoint. Thus all three 24-piece choices have a **same 40-piece face-to-face refinement**: 8 half-scale central pieces and 32 half-scale corner pieces. Cutting each edge type in two explicitly proves the edge types of a rectangular cuboid are scissors congruent even when they are not congruent. Since the central parent and its four corners partition a right cuboid, \(D(S)=-4D(K)\); the common refinement has \(D(S/2)=-2D(K)\) and \(D(E)=D(K)\), where \(E\) denotes an edge piece. The equal \(1/24\) volumes therefore still distinguish two scissors types when \(D(K)\ne0\).

Here is the phase rule stated as a parent computation. Index half-cubes by \(a\in\{0,1\}^3\), and a parent corner by \(b\). Write \(x=(a+w)/2\), and reflect \(w\) about the coordinates of \(b\) to get the local distance coordinates \(v\). Then the parent cut becomes
\[
 \sum_i v_i\le 2-d_H(a,b).
\]
If the distance is zero the cut is the plane at 2 and isolates the opposite corner; if the distance is one it is the plane at 1 and isolates the near corner. The larger distances produce no interior plane. In both nontrivial cases the half-cube must use **central parity \(|a|\bmod2\)**. If it used the other parity, that cut would slice a child cell interior. Each half-cube has such a constraint, so the phase is forced among the two choices per half-cube. The rule is independent of the parent parity and yields the 40-piece refinement above.

For a marked parent, let \(S\) denote its central shape and \(K\) its corner shape. With every child at half linear scale the count matrix is
\[
 S\longmapsto4S+8K,\qquad K\longmapsto S+6K.
\]
For example a parent corner contains its own child's central shape, three other corners in that child, and a corner from each of the three neighboring children. The central parent gets the remaining \(4S+8K\). The substitution eigenvalues are 8 and 2. Volume's evaluation vector \((2,1)^T\) has eigenvalue 8, and a nonzero Dehn evaluation \((-4,1)^T\) has eigenvalue 2; the eigenvalues match cubic volume and linear length scaling. This is a literal hierarchy with recorded incidences, and also a useful **hostile control**: the same unmarked 40-piece mesh has *two* legal coarse parents. Only the retained parent parity tells which it came from. In the Chair44 comparison one needs the contact mark and its parent map; neither an unmarked count nor strict subdivision implies unique coarsening. We do not identify the 24 tetrahedra with Chair44's 24 inverse contact classes.

## 3. The hidden Hamiltonian signal is visible even when the cube integrals agree

Let \(F\) be real or matrix-valued corner data and \(I_\pm F\) the two piecewise-affine extensions from the parent note. The difference is zero at the eight vertices. At the center \(c_{i,\epsilon}\) of a face \(x_i=\epsilon\), it is
\[
 \delta_{i,\epsilon}=\tfrac12\sum_{b_i=\epsilon}(-1)^{|b|}F(b),
\]
because the two triangulations average opposite diagonals at that address. These six marked contacts determine the difference on the entire common refinement. Their three opposite-face sums are equal to \(\tfrac12\sum_b(-1)^{|b|}F(b)\). On \(O\) the difference is one affine field, since each parent is affine there: its center constant is one quarter of the cubic contrast, and its three slopes are the opposite-face differences. Thus the contact data have four independent channels (three mixed quadratic coefficients and one cubic coefficient), not six independent scalars. A zero cubic contrast can hide a nonzero linear field on the common octahedron.

For the archived \(01,02,23\) reversal chart \(H=1+2y-2xy+2yz\) on the eight vertices. The face-center readings are \((1,-1)\) on the \(x\)-pair, \((0,0)\) on the \(y\)-pair, and \((-1,1)\) on the \(z\)-pair. Hence
\[
 (I_+H-I_-H)|_O=2(z-x)
\]
in the original cube coordinates. The parity totals and integrals agree, but the common refinement retains this nonzero pointwise comparison. For the ordered-endpoint matrix the parent note's antisymmetric corridor residue instead contributes a nonzero center value. Thus equinumerosity of the unmarked paths, marked interpolation agreement, and rigid scissors congruence are three distinct tests.

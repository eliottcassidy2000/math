# Two axial cuts on a triangular torus change the half bound by at most three diagonals

2026-12-10 · Lagrange. **PROVED.** Use the injective planar placement of the side-\(m\) triangular torus, \(m\ge4\), with the diagonal in square \((i,j)\) joining \((i+1,j)\) and \((i,j+1)\). An axial cut is a prescribed horizontal or vertical edge whose realized length is not one.

If exactly two axial edges are cut, they must be parallel and in the same physical row of horizontal edges (or the transposed vertical column). The placement is a product cylinder off that row; on the row the vertex labels switch between two reflected choices exactly twice, on one proper cyclic interval. In particular, if \(D\) prescribed diagonals remain unit, then
\[
D\le \lfloor m^2/2\rfloor+3.
\]
More generally, if all \(k\) axial cuts are in one horizontal row, then \(D\le \lfloor(m^2+3k)/2\rfloor\). This replaces an \(O(m)\) error for \(k=2\) in the [sparse-cut bound](hadwiger_sparse_axial_torus_half_loss_20261210.md). Neither sharpness of the additive three nor a statement about plane coloring is claimed.

## 1. Price for common axes in the zero-mean contact comparison

For finitely supported probability measures on unit vectors with zero means, let \(C\) be the probability that independent samples form an angle of \(60^\circ\), and \(S\) the probability that they share an unoriented axis. Then
\[
C\le \frac12+\frac S2.
\]
This interpolates from the [disjoint-axis theorem](hadwiger_diagonal_only_torus_sharp_half_loss_20261210.md). Its coefficient \(1/2\) is sharp: two equilateral direction triples rotated by \(60^\circ\) give \(C=2/3,\ S=1/3\). Equal antipodal pairs on two axes at \(60^\circ\) give equality at \(S=0\).

Maximize \(C-S/2\) over the two weight polytopes on their finite supports. By bilinearity take both weights extreme, so there are at most three atoms each; each individual atom weighs at most \(1/2\) by the zero mean. If one law is an antipodal pair, at most one of its atoms contacts any fixed opposing vector, so \(C\le1/2\). Otherwise both are nonantipodal triangles. If one triangle is wholly in a single rotation orbit modulo \(60^\circ\), zero mean forces the alternating equilateral triple, with equal weights. In its orbit an opposing atom can have at most two contacts but shares an axis with exactly one atom. Outside that orbit it has neither. The bound follows pointwise.

Now both triangles split among such orbits, with at most two atoms per law per orbit. The bipartite graph of all \(60^\circ\) contacts in an orbit is two six-cycles if all directions are available on both sides. The induced graphs on the retained atoms have at most two vertices per side. If no three-edge path occurs, the components are isolated atoms, single edges or two-edge stars. For a matching its mass is at most \(1/2\) by the atom cap. If a star has center mass \(x\), and \(z\) is the total opposing mass outside its two leaves, then \(x,z\le1/2\) because at most one opposing atom remains. All other contacts must use mass outside both the center and the leaves. The total is at most \(x(1-z)+(1-x)z\le1/2\).

The remaining three-edge path uses the orbit positions \(\{0,2\}\) against \(\{1,3\}\) in \(60^\circ\) units up to rotation and reflection. Its missing pair \((0,3)\) shares an axis. Let the two combined orbit masses be \(u,v\), and let the missing-pair endpoint masses be \(x,y\). The third atom of the first law cancels the weighted vector sum of its two orbit atoms at \(120^\circ\), so \((1-u)^2=u^2-3x(u-x)\). Hence \(x(u-x)=(2u-1)/3\), and \(u-x\le1/2\) gives \(x\ge4(u-1/2)/3\); similarly \(y\ge4(v-1/2)/3\). Both \(u,v\ge1/2\). The objective is bounded by
\[
uv+(1-u)(1-v)-\tfrac32xy
\le \tfrac12+\left(2-\tfrac83\right)(u-\tfrac12)(v-\tfrac12)
\le\tfrac12.
\]
The coefficient \(3/2\) removes the missing contact and charges its shared axis. Other shared axes can only decrease this objective.

## 2. Classification with exactly two axial cuts

A square with intact axial sides is a rhombus, by injectivity and the two circle intersections. A vertical step transports across the corresponding horizontal cycle of squares if at most one square in the band is bad; all its copies then agree. If all but at most one band have this transport, the last band is forced too: sum the vertical steps around a fixed column, whose sum is zero, and subtract the already constant steps. Thus all vertical increments are independent of column. Integrating gives horizontal increments independent of row. Every direction step has a unit copy, since two cuts cannot erase all its \(m\) copies. There can be no cuts in this case.

For mixed cuts, the vertical defect affects only its own horizontal band, and the horizontal defect affects at most one square per band. Thus at most one band can have two distinct bad squares. If two horizontal cuts are in different physical site rows, their pairs of incident bands overlap in at most one band, again giving at most one with two bad squares. Transpose for two vertical cuts. This leaves only two cuts in a single row, up to transpose.

## 3. Reflected choices in one row and their diagonal cost

Suppose all cuts lie in horizontal site row \(j=1\). Off that row all axial contacts are intact, and successive intact bands force a product \(P_{ij}=A_i+B_j\) on the remaining cylinder. In particular \(A\) is a closed unit-step walk. Each exceptional vertex shares two unit circles with centers \(A_i+B_0,A_i+B_2\), so it has one of the two labels \(A_i+B_1\) or \(A_i+B_1'\), where \(B_1'=B_0+B_2-B_1\). The centers are distinct by injectivity. If the circles are tangent there is only one choice and there are no cuts. Otherwise the two neighboring vertical increments \(b_0=B_1-B_0,\ b_1=B_2-B_1\) have different unoriented axes: equality would be tangency and opposition would identify the centers. A pair of consecutive equal row labels gives precisely the horizontal unit step \(a_i=A_{i+1}-A_i\). A pair of different labels cannot give a unit horizontal edge: its intact lower square would be a rhombus and would force the two vertical increments equal. Thus cuts are exactly switches. With two switches the reflected labels form one nonempty proper cyclic interval, up to exchanging the two labels. Such two-cut placements really exist for \(m\ge5\), by the [generic one-vertex reflection](hadwiger_sparse_axial_torus_half_loss_20261210.md#redundancy-threshold-and-a-hostile-case).

Use the virtual product with label \(B_1\) throughout to count contacts, without assuming it injective. Its vertical walk is closed and has unit increments; the virtual contact count is \(m^2C\). In each column index \(i\), the two adjacent exceptional-band diagonal tests compare \(a_i\) with \(b_0,b_1\), unchanged or exchanged when both labels agree. When they differ, one comparison is duplicated instead, so at most one unit contact is gained. Thus \(D\le m^2C+k\).

Any virtual common-axis pair \((a_i,b_j)\) is at a switch index and in one of the two exceptional bands. In all other squares a physical rhombus (exchanging the two bands when both labels are reflected) rules it out by injectivity. A switch can account for at most one common-axis pair because the two exceptional bands have different axes. Hence \(m^2S\le k\), and the weighted estimate gives \(D\le m^2/2+3k/2\).

The single-row reduction retains the local branch label in addition to the two closed marginals. This is the same structural hazard as in the [local inertia-lift obstruction](https://github.com/eliottcassidy2000/math/commit/beb504c07db2038e76a4534c87e4cb2c50b5c66a): a quotient records global directions but can delete local collisions. Here the correction is a finite count of equal axes and switches, not an arithmetic equivalence. Multiple damaged rows or columns are not reduced to independent copies of this reflection.

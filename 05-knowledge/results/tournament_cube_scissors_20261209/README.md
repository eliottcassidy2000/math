# The four-vertex tournament cube as a marked scissors dissection

The [previous cubic-filter chart](../four_vertex_prime_stencil_and_signed_cycle_20261209/README.md) fixed the three comparisons \(03,12,13\), and used bits \(x,y,z\) to reverse \(01,02,23\) from increasing order. The [earlier Pythagorean corner packing](../dehn_corner_packing_leech_zero_sections_20261201/README.md) already contains the five-cell partition of a box. This note identifies the exact reading of the tournament cube that the two ways to pack the box preserve, and the reading they do not preserve.

## 1. The requested proportions are literal

In the unit square, the triangle with vertices \((0,0),(1,0),(1/2,1)\) has area \(1/2\). Cut it down its altitude. The two outside triangles are the actual mirror images of its two halves under \((x,y)\mapsto(x,1-y)\), so this is a rigid dissection.

In a cube label the vertices \((x,y,z)\in\{0,1\}^3\). Use the four even vertices \(000,011,101,110\) as the central tetrahedron. Its edge lengths are all \(\sqrt2\), and the absolute determinant at \(000\) is \(2\), giving volume \(1/3\). Each odd vertex \(b\) spans a corner tetrahedron with its three cube neighbors, with physical volume \(1/6\). In unit coordinates the corner piece is the set \(\|x-b\|_1\le 1\) inside the box. Distinct odd corners are distance two and have disjoint piece interiors. The plane \(\|x-b\|_1=1\) contains exactly three of the central tetrahedron's vertices and separates its interior from that corner piece. Volumes exhaust the cube. Reflecting one coordinate exchanges the two parity choices, and diagonal rescaling gives the same triangulations and volume ratios in any rectangular cuboid.

The four neighbors are *volume halves*, not rigid halves of the regular tetrahedron. Even cutting into arbitrarily many pieces and reassembling by rigid motion does not turn the middle tetrahedron into two corner pieces. Write \(D(S)\) and \(D(K)\) for their Euclidean Dehn invariants. The dissection gives \(D(S)+4D(K)=0\); such a reassembly would give \(D(S)=2D(K)\), forcing \(D(S)=0\), contrary to the [regular-tetrahedron obstruction](https://www.sciencedirect.com/science/article/pii/S000187082400272X). The same argument applies to each cuboid with nonzero corner Dehn invariant, in particular the old Pythagorean boxes. In the affine category, bisect the middle tetrahedron at an edge midpoint. Each half has a volume-preserving affine bijection to a corner piece. This is a concrete instance of the [equi-views distinction](https://github.com/eliottcassidy2000/math/commit/0e58d9c1594c6c7bd70de9a1394a66cba6b8e5c9) and of the [tournament fiber versus counting distinction](https://github.com/eliottcassidy2000/math/commit/6846af7ce4692636529b004e2d6b3418c00242d9).

## 2. Exact geometric readout

For any corner values \(F(b)\) in a real vector space, let \(I_+F\) be continuous and affine on each cell of the even-center packing; define \(I_-F\) by choosing the odd center. The average of an affine function on a tetrahedron is the average over its four vertices. Each even vertex participates in the central simplex and in three corner pieces, each odd vertex in one corner piece. Thus for a box \(B\)
\[
\frac{1}{|B|}\int_B I_\pm F
= \frac18\sum_b F(b)\ \pm\ \frac1{12}\sum_b(-1)^{|b|}F(b).
\]
In particular the difference between the two packing averages is one-sixth the full three-switch contrast. The average of the usual multilinear interpolation is the flat \(\frac18\sum_b F(b)\). At the axis-symmetric center the two piecewise-affine interpolants are instead the mean of the four corresponding parity values, so the pointwise difference there is one-quarter of the same contrast. No extra continuous orientations are asserted to be physical tournaments.

For layer-constant data the contrast is exactly \((1,-3,3,-1)\). With Hamiltonian count \(H\) on the original chart the two parity lists are \((1,1,1,5)\) and \((1,1,3,3)\). Both sums are \(8\); both geometric averages are \(2\). The lists are not equal, so the equivalence cannot be obtained by a bijection matching one entire tournament to another of the same Hamiltonian count.

## 3. What actually pairs: paths with their direction forgotten

For *any* three free comparisons on four labeled vertices, there is an involution on pairs (board, directed Hamiltonian path) that switches parity and preserves the full labeled **undirected** path:

* If a free comparison is not an edge of the path, flip the first such comparison in a fixed order and keep the path. The choice of comparison stays unchanged in the reverse move.
* If the path uses all three free comparisons, those are exactly its three edges. Flip all three and read the path backward. This again changes parity, and the reverse move chooses the same case.

This proves equal counts on the two parity sets **separately for each labeled undirected route**, not merely a match of totals. For a route using all three comparisons reversal is necessary to preserve that route across the two parity sets: the original directed route fixes all three bits. Its antipodal move throws away exactly the endpoint direction. For the original chart this is route \(1-0-2-3\). Its forward version occurs at \(100\), its backward version at \(011\). If \(M_{ij}\) counts paths starting at \(i\) and ending at \(j\), the even-minus-odd matrix contrast is therefore \(E_{31}-E_{13}\), and the normalized signed difference between the two packing integrals is \((E_{31}-E_{13})/6\). Any route probe invariant under reversal is safe. The directed endpoint probe is not. If the chosen three comparisons do not form a spanning undirected path, the second case never arises and even the ordered path is preserved.

The executable replay checks all \(20\cdot8=160\) labeled three-faces of the full six-comparison cube, every path atom, and the exact criterion for detecting endpoint orientation. Exactly \(12\cdot8=96\) faces have a nonzero antisymmetric endpoint residue.

### The fixed-spine metagraph chart

If instead we fix the actual directed spine \(0\to1\to2\to3\), the free comparisons are \(02,03,13\). Their graph is the complementary spanning path \(2-0-3-1\). The two packings now read \((1,5,5,5)\) and \((3,3,5,5)\), both summing to \(16\), with matrix residue \(E_{21}-E_{12}\). The [metagraph complement-line move](../four_vertex_pentagon_quartet_atlas_20261206/README.md) flips all free arcs, i.e. it is the antipodal map of this same geometric cube. For the exceptional route it is precisely the second branch of the path bijection. For other paths the bijection is a single-coordinate switch, not a complement-line pairing. In particular the four complement pairs do not separately balance their Hamiltonian counts.

## 4. What scales

Let \(S\) be a nonempty set of free comparisons on \(n\) labeled vertices and fix the others. On each labeled undirected Hamiltonian route \(R\), there are three cases. If \(S\not\subseteq R\), the unused-comparison pairing works. If \(S=R\), the two orientations are opposite corners and pair exactly when \(|S|\) is odd. If \(S\subsetneq R\), the fixed edges of \(R\) allow at most one orientation, and any allowed orientation forces all the free bits; such a route atom cannot cancel with another board while keeping its route. In particular on even \(n\) the maximal \((n-1)\)-switch test always cancels for the unmarked Hamiltonian count, even route by route. This does not say smaller tests vanish at larger orders.

Thus the five-cell packing represents the cubic signed readout, not an asserted isomorphism of metagraphs: the corners are eight labeled comparison states, not eight tournament isomorphism classes. Geometrically the lost mark is a length-weighted dihedral angle; combinatorially it is the orientation of a corridor. They are distinct invariants with the same operational role: they survive the allowed moves and obstruct an upgrade from equality of totals to equivalence with the mark retained.

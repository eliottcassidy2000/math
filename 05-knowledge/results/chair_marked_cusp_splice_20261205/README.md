# Chair-marked refinement and a compact triangulated satellite exterior

Continues [the marked four-sphere extraction](../four_sphere_marked_torus_extraction_20261205/README.md) and [the 54-tetrahedron Hopf control](../tetrahedral_pachner_hopf_gauge_20261205/README.md). This is an actual three-dimensional satellite exterior with its surviving peripheral coordinates, for the local choice p=11. It is not a four-dimensional bar, is not an admissibility certificate for p=11, and is not the closed exotic sphere.

## Exact cusp splice, from ideal markings to a compact volume

1. Read the Figure-4 link exterior (seven ideal tetrahedra) and primitive meridian/longitude data from the earlier replay, with its crossing-circle cusp marked as 0. Read the analogous companion data for T(2,11).
2. Treat each peripheral normal curve as a signed flow across cusp triangle sides. Dual intersection weights give a pair of closed edge cochains. Solve a rational graph Laplacian to distribute their lifts, normalize the two periods to (1,0) and (0,1) using a unimodular matrix verified by integrating the actual dual flows, and verify nondegenerate consistently oriented triangles with total area one. Lifts on shared sides differ by the same integer translation at both ends, checked exactly. A degree-one map of this kind is a PL homeomorphism: each vertex link has positive winding and interior multiplicities add to one.
3. The first harmonic solve on the original companion triangulations has flat triangles (there are identified corners). Do not round them away. Barycentrically subdivide, preserving original-corner coordinates, and solve again. The companion at 11 passes after one subdivision; the 5 and 7 controls require two. Once signs are strict, round each *vertex orbit* jointly on the coarsest tested dyadic grid passing the area check, leaving every period unchanged. The Figure-4 cusp chart passed at 3 bits and the 11 companion at 14 bits. The 5 and 7 controls passed at 27 bits. Finite positive area gives a simple termination reason for the dyadic step, rather than unbounded compatibility.
4. In those marked coordinates impose the exact meridian–longitude exchange (x,y) -> (y,x), not a quarter turn. Clip and intersect rational triangle lifts and triangulate each overlap. The actual common cusp triangulation for 11 has f-vector **(2,486, 7,458, 4,972)**. Every triangle carries both original ideal corners and both original barycentric-coordinate lists. Verify every edge is paired with opposite orientation, every old face is filled once by exact area, and both peripheral periods are transported. An independent unrounded 5 example yields (2,654, 7,962, 5,308).
5. Extend the common refinement into the volume: cut each ideal tetrahedron into a combinatorial truncated tetrahedron, replace its relevant triangular faces by the overlay, triangulate each shared hexagon by coning its edge subdivision, and cone the whole cell boundary to its center. Glue the refined hexagons by the original recorded face permutations. Glue the cusp triangles by the marked overlay, not by a census lookup. This yields **13,440 tetrahedra** as a generalized face-pairing list. Regina checks that the result is connected, valid, compact and orientable, with one torus boundary and Euler characteristic 0. The remaining cusp faces carry the original D(0) peripheral triangle positions. Mayer–Vietoris verifies H1 = Z: linking number zero gives λ_J = 0 in the link exterior, and the gluing kills both μ_J and μ_T, leaving μ_D(0).
6. The result identifies the satellite exterior by relative construction, not by matching H1. Its finite gluing map still needs to be carried through the boundary 1-handle into H(K(p)) and the bar S^1×H(K(p)). The selected pair for the Khovanov detector is a separate condition.

Replay commands (from this directory, copy the old archive's out/ inputs first; use SymPy and Regina, tested with Regina 7.4):
\`\`\`sh
mkdir -p charts
python cusp_chart.py out/figure4_link.json > charts/link.json
python cusp_chart.py out/companion_11.json > charts/companion_11.json
python cusp_splice_overlay.py charts/link.json charts/companion_11.json > splice_11.json
python splice_volume.py out/figure4_link.json out/companion_11.json splice_11.json > volume11_cert.json
\`\`\`

## Chair44: a parent map only helps if it remembers the boundary

[Chair44 in the project](../recursive_interfaces_20261016b.md#6-boundary-composition-recursion-modes-and-the-lawvere-boundary) uses unique coarsening: a translation period compatible with every level must be divisible by arbitrarily high powers of two. See [Goodman–Strauss](https://annals.math.princeton.edu/articles/12903) on local matching rules forcing a hierarchy. Our cusp meshes are finite and periodic, not aperiodic tilings. The useful transfer is narrower: keep the unique recorded **parent incidence on both sides** of each fine triangle, and use strict checks to decide whether coarsening is legal. Two valid refinements that have the same counts but different period maps cannot be substituted for each other. In the code, even wrapping a vertex through a tile seam is an explicit common affine translation, not a guess from proximity.

The toy control makes the compression tangible. Each solid torus was C3 times a disk triangulated by a three-triangle fan, costing 27 tetrahedra. A single 2-simplex is the same disk relative to its three boundary edges; use the staircase product with C3 to get nine tetrahedra each. The common grid still has 18 boundary triangles and still exchanges the two marked periods. The two volumes share exactly their torus boundary (an interior disk triangle varies in all three labels of a coordinate, which the other volume cannot do). Thus **54 compresses to 18 tetrahedra** without changing the marked interface. The f-vector of the closed Hopf control is (9,27,36,18). No global minimality assertion.

## 54 versus 55: a fixed mark changes the return question

In the [Moore order-55 closure squares](../moore_order55_closure_squares_20261128/README.md), fixing a returned branch removes one symbol from a 55-symbol ledger and leaves a **54×54** derangement-margin screen. The torus control's 54 is instead a fan cost, as the 18-tetrahedron replacement proves. The shared operation is specifying the invariant data that must survive a chart change, not identifying the two counts.

There is an independent exact bridge to the [Fibonacci/triangular 1,3,21,55 work](../golden_square_packing_index_55_20261203/README.md). Let Q=[[0,1],[1,1]] be the golden step and P=[[0,1],[1,0]] the *plain* torus exchange. If a finite-index lattice L is stable under both, it is stable under Q-P=diag(0,1), hence under both coordinate projections. The exchange forces the two axis steps to be equal, so precisely the lattices mZ² are possible. Their indices are squares. Of the four indices 1,3,21,55 only 1 can support both maps on that same lattice. This does not prohibit choosing a gluing between different marked charts.

The old golden lattice of index 55 is x ≡ 7y (mod 55); the plain exchange sends it to x ≡ 8y. Their intersection is 55Z², of ambient index 3,025. The **signed** quarter-turn instead sends it to x ≡ -8y, the other golden-stable index-55 chart. This is an example where forgetting the sign changes which chart is legal. We do not impose golden equivariance on the actual knot surgery.

## Carry-forward checkpoint

The output records the relative cusp gluing itself and the surviving boundary labels, so the next build should not restart from ideal or unmarked tetrahedra. The next operation is the boundary 1-handle and its self-curve markings. This resolves a genuine 3D subassembly, not the four-dimensional closure or the detector binding.

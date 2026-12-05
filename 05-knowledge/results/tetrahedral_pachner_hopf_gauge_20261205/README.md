# The six tetrahedral ports, the Hopf Pachner seam, and a gauge-theory blind spot

Continuations: [guarded six-arc moves](../smooth4_poincare_pachner_tournament_20261205/README.md), [marked cap and cusp extraction](../four_sphere_marked_torus_extraction_20261205/README.md), [four-vertex signed return](../four_vertex_signed_return_20261205/README.md), [simplicial Wilson/Fano](../session34_gauge_representations_20261023/gauge/SIMPLICIAL_WILSON_FANO.md), [Yang–Mills observability](../session272_yang_mills_bridges_20261111/SYNTHESIS.md), and [Hopf and common boundary transport](../hopf_sierpinski_port_recovery_20261023/REPORT.md). The [exact replay](replay.js) produces literal local facet lists, a relative clutching map, and two Wilson configurations. It does not produce the exotic closed manifold, nor settle any continuum gauge problem.

## 1. Six edges encode the local move, not the global guard

Fix six labeled points $U$. Its six 4-simplex slots are indexed by $i\in U$, the omitted vertex of $U-\{i\}$. Give them the six edge names of a separate marked tetrahedron. Its six arc orientations relative to a fixed reference give exactly the six occupancy bits. A bistellar move flips all six bits, a local converse on this four-site chart. Nontrivial occupation weights are 1 through 5; $1\leftrightarrow5,2\leftrightarrow4,3\leftrightarrow3$ are the move sizes. There are $2^6-2=62$ candidate nontrivial orientations of the move, before the global guard. This is not an identification of the six support vertices with the four tetrahedral vertices. The vertex labels are retained; arbitrary relabeling of the tetrahedron does not act as an arbitrary permutation of the six slots.

For the balanced split, take three slots to be the edges of a star from the tetrahedral root, and the other three to be the opposite triangle; pair each star edge with its unique disjoint edge. The diagonal $S_3$ permutes the three opposite pairs and the external $S_2$ exchanges star and triangle by taking the opposite edge of every pair. These operations commute. They form $S_2\times S_3$ on the marked ports, the stabilizer of a pair of opposite faces of the octahedron of edge midpoints. The $S_2$ operation here is not a relabeling of the original four vertices; no tetrahedral relabeling exchanges a star with a triangle. In the balanced input pattern, swapping these banks takes the occupancy pattern to its complement. The code does not supply the link or absence guard; those depend on cofacets outside the six slots.

## 2. The 3-to-3 seam actually is a Hopf seam

Take disjoint 2-simplices $A=012$, $B=345$. The move exchanges $\Delta A*\partial\Delta B$ and $\partial\Delta A*\Delta B$. Both are 4-balls, with common boundary
$$\partial\Delta A*\partial\Delta B=C_3*C_3\cong S^3.$$
It has $f$-vector $(6,15,18,9)$. In complex coordinates the join is
$$(\theta,\phi,t)\longmapsto (\sqrt t\,e^{i\theta},\,\sqrt{1-t}\,e^{i\phi}).$$
The two endpoint circles are the two coordinate fibers of the Hopf map to $\mathbb{CP}^1$ and have linking number of magnitude one. The middle torus is the Clifford torus. Its two sides are solid tori whose meridian and longitude are interchanged. Thus this is not just a use of the integer three twice.

On the join, permuting the three vertices of **both** circles in the same way and exchanging the two circles reproduces the port subgroup $S_2\times S_3$. The cyclic order-three subgroup acts by common phase, so it fixes the point of the Hopf base; exchange moves the marked fibers. Simultaneous reflection of the two circles preserves orientation of the total 3-sphere. This Hopf-bundle calculation is distinct from the [Brendle–Hung sectional-curvature result for $S^2\times S^2$](https://arxiv.org/html/2608.19068v2).

There is a second exact marking example if $S_2\times S_3$ denotes **spheres** rather than permutations. Identify $S^3$ with $SU(2)$, with Hopf circles acting by right multiplication. The quotient of $S^3\times S^3$ by the diagonal right circle has diffeomorphism
$$[g,h]\mapsto (gS^1,hg^{-1})\in S^2\times S^3.$$
The residual circle bundle over $S^2\times S^2$ has class $(-1,1)$ up to oriented conventions, by the quotient character $(z,w)\mapsto w/z$. This is different from the class $(0,1)$ of the product pullback of just the second Hopf fibration, despite the diffeomorphic total spaces. Keeping the marked fibration matters.

## 3. Yang–Mills and QCD: an exact gluing test, and what the local traces miss

Put \(U_{ij}\in SU(N)\) on the six ordered tetrahedral edges, with \(U_{ji}=U_{ij}^{-1}\). A vertex change of frame acts by \(U_{ij}\mapsto G_i U_{ij}G_j^{-1}\). Define the based triangle holonomy \(H_{ijk}=U_{ij}U_{jk}U_{ki}\). On the same basepoint,
$$H_{012}H_{023}=(U_{01}H_{123}U_{10})H_{013}.$$
Both sides equal the square return along \(0,1,2,3,0\). In a general nonabelian group the transporter is essential; in the cut-switch sign model it drops out and this becomes the four-face XOR check. This is an instance of [lattice Bianchi with transported plaquettes](https://www.sciencedirect.com/science/article/pii/0550321382902310).

In the root-star gauge put \(U_{12}=X,U_{13}=Y,U_{23}=Z\). Take two triples of unit quaternions:
\[
(X,Y,Z)=(i,j,i),\qquad(i,i,j).
\]
Regard them as \(SU(2)\) matrices and embed by \(M\mapsto\operatorname{diag}(M,1)\) in \(SU(3)\). The four triangle traces are \((1,1,1,1)\) for both. The square \(XZ\) has trace \(-1\) in the first and \(+1\) in the second. Thus a scalar sum or even the entire four-triangle Wilson trace table loses a seam-relevant distinction. This is a finite QCD-style observer test, not a confinement, continuum, or mass-gap result.

## 4. Even knowing the entire low-dimensional clutching data can miss charge

The two move balls glued on their Hopf boundary form the standard \(\partial\Delta^5\cong S^4\). Clutch trivial \(SU(2)\) bundles over the two balls by \(g:S^3\to SU(2)\). The matrix of the unit quaternion \((z,w)\) gives a degree-one clutching, so \(|c_2|=1\); the block embedding into \(SU(3)\) retains \(c_2\). See [Atiyah–Jones on instantons](https://doi.org/10.1007/BF01214355) and the [clutching computation](https://math.montana.edu/rgrady/documents/Gauge_Notes_Dec25.pdf#page=119). **A nonzero charge already occurs on standard \(S^4\)** and does not by itself detect an exotic smoothing.

There is a literal simplicial demonstration of the lost data. Refine just one of the nine boundary tetrahedra by an inner tetrahedron and a product collar of its boundary (12 more collar tetrahedra plus the inner tetrahedron replace one old tetrahedron). Map every original vertex to vertex 4 of the target \(\partial\Delta^4\), and the four inner vertices to 0,1,2,3 respectively. This is simplicial; exactly one tetrahedron maps onto the interior of target facet 0123 with local degree of magnitude one. All original triangles map constantly, exactly as for the degree-zero map. Thus **even a perfect match on the original 2-skeleton does not decide the three-dimensional winding, hence cannot decide the four-dimensional Chern number**. This is a separate blindness from the face-trace example; the clutching map and a lattice connection are not the same observable.

## 5. One useful new control for the actual exterior assembly

The replay constructs the two marked solid tori \(D^2\times C_3\) and \(C_3\times D^2\) with processable vertex lists: 27 tetrahedra each, common grid of 18 boundary triangles. The exchange \((i,j)\mapsto(j,i)\) is simplicial on that grid; the distinguished meridian/longitude cycles are exchanged. The 54-tetrahedron closure is the Hopf pair of solid tori above, hence \(S^3\). This is an exact meridian–longitude swap control for the cusp compiler in the [marked extraction](../four_sphere_marked_torus_extraction_20261205/README.md). It is not a triangulation of the Figure-4 satellite splice: the latter still needs a certified comparison of its actual peripheral normal curves with this marked grid.

The 3-to-3 move itself preserves the smooth type. To build the paper's closed exotic board, retain both the marked cusp maps and the actual derived detector, rather than use local Hopf linking, a Wilson trace, or a nonzero Chern charge as a substitute. The new concrete tests catch three distinct errors: a wrong port involution, a wrong meridian–longitude transport, and a clutching degree lost by the observer.

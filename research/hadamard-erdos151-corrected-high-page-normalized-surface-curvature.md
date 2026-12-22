# Corrected four-page surface theorem: normalization and nonnegative curvature

Shannon's [75-type local link census](https://github.com/eliottcassidy2000/math/blob/418708d1b0ac13b147a6d4493fd3e37162d0123e/research/shannon-erdos151-degree-nine-four-page-platonic-surface-catalog.md) remains a useful structural input. The physical site/edge distinction changes what follows from it.

In a minimum K4-free degree-nine obstruction, the five-page paired-star theorem gives page cap four. Let Q contain precisely the original four-page edges, and X its triangular face complex, discarding unused edges. The link of X at v is a SUBGRAPH, not necessarily the whole graph induced on degree-four sites in the original link: a triangle with page profile (4,4,3) joins two degree-four sites but is not an X-face. Thus even when the induced high-site graph is C4 plus an isolate, the actual face-link may be P4 (three edges), two disjoint edges, or other subgraphs. This prevents asserting the earlier four-component catalog without another physical condition.

**Corrected theorem.** Separate each vertex into one vertex for each nonempty connected component of its actual X-link. Each resulting component is a genuine simplicial surface with boundary. Its interior degrees are exactly four and boundary degrees are two, three or four. Its Euler characteristic is nonnegative. Every closed component is an actual octahedron in the original graph and is universally removable. A component with boundary is either a disk, an annulus or a Möbius band. In the zero-Euler-characteristic cases all vertices are on the boundary, with degree four. In a disk, if I is the number of interior vertices, and b2,b3 the numbers of degree-two and degree-three boundary vertices, then
```
2 I + 2 b2 + b3 = 6.
```
In particular at most three interior vertices, but potentially arbitrarily long degree-four boundary strips. This is a finite curvature budget, NOT a four-component enumeration.

## Proof

Every original high-site link graph in the audited degree-nine page-cap-four core is a subgraph of C4 plus an isolated site, or one of the smaller path/edge types. Every actual nonempty component is therefore a path of length 1,2,3, or C4. Each high original edge is in one or two high faces because its endpoint has a path/cycle link of maximum degree two. The normalization is well defined: all faces incident to the same original edge share its corresponding vertex in each original endpoint link and therefore land on the same two split vertices. Thus each original edge maps to exactly one edge, with no loops or parallel edges; faces have three different original vertices. All normalized links are connected paths or C4. This proves the surface assertion without requiring components of the original complex to be vertex-disjoint.

For each connected normalized surface the usual face/edge count gives
```
6 chi = sum_interior(6-deg) + sum_boundary(4-deg).
```
All terms are nonnegative, and every interior vertex contributes 2. A closed surface therefore has chi>0. Its interior vertices are all degree four, so V=3 chi. The chi=1 possibility has V=3, impossible for a simple degree-four graph. Thus chi=2,V=6, graph K(2,2,2) and its eight faces. Two different normalized vertices of this closed component cannot map to the same original vertex because each has four distinct incident edges, requiring >=8 high sites at that original link; the maximum in the atlas is five. Hence it is an actual octahedron in G, eliminated by the [complete six-star collar proof](https://github.com/eliottcassidy2000/math/blob/cf940db265361c7c67cbdac60571ca90ecc6505f/research/hadamard-erdos151-degree-nine-octahedral-six-star-reinsertion.md).

With boundary, nonnegative Euler characteristic forces disk (chi=1), annulus or Möbius band (chi=0), by surface classification. The zero sum forces I=0 and all boundary degrees four. For a disk, the curvature formula reduces to the displayed budget. A boundary degree-four vertex has an actual link P4, which must sit in an induced-degree-four C4. Its two boundary neighbors therefore have an original edge connecting them, of page at most three, otherwise it would close the face-link and not be a boundary vertex. This is a concrete low-page closing chord at EVERY flat boundary vertex. It is a natural next target for propagating the small-rim gluing and two-star atlas along the zero-curvature strips.

## Implications and scope

The original wheel removal remains valid after adding the third C4 collar (see [corrected three-chart proof](https://github.com/eliottcassidy2000/math/blob/e9cad62faafb4a8233f1fdffa1038865d369d07f/research/hadamard-erdos151-degree-nine-four-spoke-wheel-five-star-reinsertion.md)). The previously posted diamond bank is valid within its two-middle/eight-tip chart class, but extending it to the wider high-site universe requires a separate named book-consistency filter. The normalized surface result does not claim the existence of any flat strip in a minimum obstruction. It isolates exactly what the atlas proves, and identifies curvature versus missing-edge residual as the right next object.

Three older source connections:
* [October pants cuff holonomy](https://github.com/eliottcassidy2000/math/blob/e0220cda5858512181ba794c2e5ad369958f50e3/05-knowledge/results/pants_boundary_holonomy_20261011b.md): local boundary records and global gluing must be separated; normalization explicitly retains every component of the local link.
* [Horned-sphere optional chord budget](https://github.com/eliottcassidy2000/math/commit/5055937d4b8be779b2e6e3b1b0d07e213e20ceef): a nominal surface cut may have a physical closing chord, which here is the low-page edge joining endpoints of P4.
* [October Hopf-Sierpinski electrical pairing](https://github.com/eliottcassidy2000/math/blob/e6af8a6222eef80f3f4f7cc72782f1885914a367/05-knowledge/results/hopf_sierpinski_port_recovery_20261023/AUDIT-electrical-pairing.md): identifying separately lifted strands loses connectivity; splitting the disconnected face-link restores the actual incidence surface.

Unrestricted Erdős 151 and degree nine remain open.

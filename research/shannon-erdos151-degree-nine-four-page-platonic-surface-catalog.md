# Erdős 151: exact four-page Platonic surface components and the 3,5,7,9 face-selector dictionary

Start with [the five-page double-star reduction and 75-type residual link atlas](https://github.com/eliottcassidy2000/math/blob/504d4241ba8978d317d002087aefee3f96d35ed9/research/shannon-erdos151-degree-nine-five-page-double-star-extension.md). In a hypothetical vertex-minimal K4-free max-degree-nine obstruction to triangle-NAE coloring, every link is hostile and all page counts <=4. Let Q be the graph of four-page edges, and X its two-dimensional triangle complex (only keep vertices/edges belonging to at least one triangle of Q).

The exact 75-type enumeration establishes that the induced degree-four-site graph inside an original vertex link is one of empty, an independent set of size 1,2,3, one edge plus isolate, a two-edge path plus isolate, or C4 plus isolate. After removing isolates (edges not in a Q-triangle), every nonempty vertex link of X is a single edge, P3, or C4. Thus X is a finite genuine triangulated 2-manifold with boundary, possibly disconnected; distinct triangle components cannot share a vertex. In particular high triangle overlap is not an arbitrary hypergraph.

## Euler curvature classification

For a connected surface component, every interior vertex has degree 4, boundary vertices degree 2 or3. The elementary triangulated-surface identity is
6 chi = sum_interior (6-d(v)) + sum_boundary (4-d(v)).
Proof: using 3F=2E-E_boundary and E_boundary=V_boundary, substitute chi=V-E+F. Every summand is positive, so chi>0.

Closed components have 2V=6 chi. Closed connected surfaces have chi<=2; chi=1 would force V=3 which cannot give degree-four simplicial links. Hence chi=2, V=6, every vertex degree4, so the graph is the complement of a perfect matching: the octahedral surface (8 triangular faces).

A connected component with boundary and positive Euler characteristic is a disk. If I,B are numbers of interior/boundary vertices, then 2I+B<=6, B>=3. Therefore I<=1. With I=1 its degree4 needs at least four other vertices, so B=4 and the component is the four-spoke wheel (four faces). With I=0, all vertices lie on the boundary polygon and have degree at most3. A triangulation with at least three faces has a face incident to two internal diagonals (dual tree with >=3 vertices); those diagonals share a vertex, forcing boundary degree>=4, contradiction. The two possibilities are one triangle and two triangles sharing an edge (diamond).

So the all-four-page triangle components are EXACTLY drawn from four models: triangle, diamond, four-spoke wheel, octahedron. These are allowable local models under the atlas, not a claim that every model appears in an actual global minimum obstruction.

## Exact face-selector counts

Require exactly one red edge per high triangle, with all other edges of this component blue. A red internal edge pairs two adjacent faces in the dual graph; a red boundary edge covers one dual face, with its particular boundary side marked. Thus this is a monomer-dimer model on the actual dual with boundary monomer multiplicity, not merely a face-color count.

- Triangle: 3 choices of red boundary side.
- Diamond: 1 choice selecting the shared diagonal, or 2*2 boundary choices when not selecting it, giving 5.
- Four-spoke wheel: dual C4, one boundary edge per face, giving 1+4+2=7 matchings.
- Octahedron: dual cube, perfect matchings, giving 9 (choose all four edges in a fixed vertical direction: 1; choose two vertical edges whose corresponding vertices of the base square are adjacent: 4; choose none: 2*2=4; no case with exactly one or three vertical matches). Therefore the ordered catalog reads **3,5,7,9**.

This gives a local bank of exact-one-face selectors, all triangle-free on their high component. Edges of Q not in high triangles remain unconstrained by this face system. The surrounding mixed (3,3,4) and (3,4,4) literal/long-rim constraints still interact with these banks, so this is not yet a maximum-degree-nine theorem.

The graph-theoretic origins of the four models (degree-four port links, one vertex's two-shore repair, and positive Euler curvature) are independent of the numerical odd progression. The actual counts and the geometric transition are exact, not numerological evidence for any unrelated conjecture.

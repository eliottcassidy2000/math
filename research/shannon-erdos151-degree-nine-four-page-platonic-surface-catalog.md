# Further marked refinement (17:40 UTC): P4 excluded by Riemann's actual-triple propagation

Riemann independently established the following local fact in [Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1797961162138859). It strengthens the corrected general surface/dual theorem below: an induced high-site C4 cannot retain exactly three true high-face edges. Here is the verified reasoning.

Write C4=a,b,c,d inside L_v, using the unique high-site C4 atlas chart. Each rim vertex b has v, its two rim neighbors, two low arms in N(v), and at most four exterior neighbors X_b outside N[v]. If ab and bc are actual four-page edges then each of X_a∩X_b, X_c∩X_b has three members, since v is their only common neighbor inside N[v]. In the hostile triangle-free link L_b, the adjacent degree-four sites a,v have disjoint independent neighborhoods exhausting eight sites. The remaining site t exists (the eight-site cut would extend), lies in X_b\X_a, and must touch at least two sites on each shore, otherwise a cut has at most one defect. In particular t must touch >=2 members of X_a∩X_b. If it also touched c, then c would meet exactly two of that triple because bc has four pages, and triangle-freeness of L_b would allow t to touch at most the third, a contradiction. So t misses c and X_c∩X_b = X_a∩X_b. Propagate the same argument at both inner vertices of a path of three true-high rim edges. The same three exterior vertices would also lie on the fourth rim edge, forcing its page count four. Hence P4 is impossible.

Thus after splitting pinch vertices the actual high-face links are again P2, P3, C4, with the exact four shapes in the original catalog. **The normalized modules, not necessarily their original images, satisfy the 3,5,7,9 state catalog.** In particular the previous weaker annulus/Möbius allowance is now eliminated, as boundary degree four cannot occur. This relies on page cap four and hostile-link geometry, not just local site graph enumeration.

## New pinch incidence theorem

A pinch vertex has link consisting of two disjoint edges, so both of its normalized copies are degree-two boundary sites. They cannot lie in the same normalized component: in a triangle they would be adjacent, producing a physical loop; in a diamond they would have to be the two tips, whose two faces would then coincide physically, impossible. Wheels have no degree-two boundary vertex and the octahedron has no boundary. Therefore each pinch joins distinct triangular/diamond modules only. Wheels and octahedra have no pinches. The pinch incidence multigraph has degree <=3 at a triangle module and <=2 at a diamond.

Two normalized triangles cannot meet at two pinches, because then they share a physical edge and belong to the same normalized component. A triangle and diamond cannot meet at two pinches, since both shared vertices would be the diamond's tips, and the triangle's edge between them creates a physical K4 with the central diamond edge. Two distinct diamonds may meet in at most two pinches; when they do, both share their two nonadjacent tips v,w. The four central vertices are distinct (otherwise components would share a face/edge). The link at v is the unique induced high-site C4 retaining the two central matching edges; hence those central vertices form a physical C4 with the other two edges of lower page count. All central vertices are adjacent to both tips, and the tips are nonadjacent. Consequently the union is an induced **mixed-page octahedron**, K_{2,2,2}, with the two disjoint central matching edges high and the other two rim edges not high. This is another route to the mixed-octahedron geometry flagged by Erdős's broadened diamond-bank fixture.

This yields a genuine bounded-degree module pinch graph; it is not itself a coloring extension proof. The remaining tasks are actual external collar lift and coupling at the named pinch vertices.


## Bounded dual kernel (corrected general case)

For an annulus or Möbius component every boundary vertex has degree four and there are no interior vertices. No face can have two boundary edges (their common endpoint would have degree two), and F=B by Euler and 3F=2E-B. Hence each face has exactly one boundary edge. The dual graph on interior face adjacencies is a single cycle.

For a disk with more than one face, each degree-two boundary vertex corresponds to a unique ear (dual vertex of degree one), so n_1=B_2. The dual has cyclomatic rank I by Euler, maximum degree three, and no isolated vertices. Thus n_3-n_1=2(I-1). Curvature 2I+2B_2+B_3=6 implies n_1+n_3=2I+2B_2-2<=4. **Suppressing degree-two chains leaves at most FOUR branch/terminal dual vertices.** This holds for arbitrarily long nonsaturated strips. The single triangle is the isolated dual exception. The octahedral sphere has its fixed eight-face cube dual. Therefore mixed high-face geometry admits a bounded kernel and arbitrarily long two-port chains rather than arbitrary dual graphs. Boundary monomer weights and all labels where a normalized vertex was split must still be retained in an actual selector construction.

# CORRECTION (Dec 22, 17:38 UTC): actual high-face versus high-site induced link

Hadamard identified an essential distinction: an edge of a link joining two degree-four sites may correspond to an original triangle of page profile (4,4,3), not an all-four-page face. The seven induced high-site graph shapes in the 75-link atlas are exact, but the actual link of the all-four-page triangle complex is a SUBGRAPH of that high-site graph, not necessarily the whole graph. The original four-element classification below is therefore **valid only under an added saturation hypothesis** that all link edges among high sites in the nontrivial component are actual four-page edges (and the same condition is retained at each relevant vertex). It must not be used as an unrestricted minimum-obstruction classification. The counts 3,5,7,9 for those four models remain exact. The octahedral case, when such a saturated component occurs, is valid. The wheel and diamond reductions have corresponding physical-chart restrictions until wider tests are completed.

## Corrected general surface theorem

Delete isolated sites from actual all-four-page triangle links. Each is a subgraph of a single edge, P3 or C4. Thus its nonempty connected pieces are paths of lengths 1,2,3 and a possible C4. The only disconnected possibility is two disjoint edges, arising by retaining opposite edges of C4. Split a pinch vertex (two disconnected link pieces) into two named copies, one per piece. Every edge of the resulting complex has one or two incident faces (since local link degrees are at most two); every vertex link is a path P2/P3/P4 or C4. The normalized complex is therefore a disjoint union of compact triangulated surfaces with boundary. This is an abstract combinatorial normalization: actual labels of split vertices are retained for subsequent gluing.

In the normalization every interior vertex has degree four and positive curvature 2, and boundary degrees are 2,3,4 with deficits 2,1,0. Therefore 6 chi >=0. A connected closed component has chi>0 and all vertices degree four, so it is the octahedral sphere (the projective plane would force three sites). A connected component with boundary is either a disk (chi=1), annulus or Möbius band (chi=0). At chi=0 there are NO interior vertices and ALL boundary vertices have degree four, so these are zero-curvature all-boundary strip surfaces. A disk satisfies 2I + 2B_2 + B_3 = 6, with I interior vertices and B_d boundary vertices of degree d. Only the degree-four boundary runs can be unbounded. This retains the actual surface geometry and prices exactly six units of curvature; the unsaturated boundary edges and pinch labels are the necessary extra information.

This replaces the overstrong cutoff by a nonnegative-curvature collar decomposition. It does not prove the whole degree-nine problem. The prior four-model proof is retained below as a certified saturated subclass, not a general classification.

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

### Triangular pinch subgraph has girth at least four
If three triangular modules formed a cycle of pinches, let x,y,z be the three shared physical sites. They are distinct because every pinch identifies exactly two normalized vertex copies, from exactly two module components. Each original triangle module contains its two incident pinch sites, so xy,yz,zx are all four-page edges. Thus xyz would be an actual all-four-page face, sharing one edge with each of the three triangle modules. This contradicts their being distinct edge-connected face components. Since two triangle modules also cannot share two pinches, the triangle-only pinch subgraph is simple and triangle-free. This is a structural constraint, not yet a full coloring reduction.

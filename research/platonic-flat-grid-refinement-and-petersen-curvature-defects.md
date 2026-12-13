# Literal flat patches on Platonic refinements and the Petersen quotient

The [3→5 duality atlas](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/three_to_five_duality_berggren_platonic_petersen_faces_20261208.md) identifies a signed fold and the projective Petersen map. The fold itself forgets incidence. The construction below supplies actual incidence-preserving *patches* and a curvature ledger for what cannot stay flat.

## Triangular and hexagonal patches

For each regular triangulated sphere (tetrahedral, octahedral, icosahedral), divide each edge into k equal intervals and each triangular face into the standard k² small triangles, matching boundary subdivisions. Away from the original vertices this is locally the triangular plane tiling in the intrinsic piecewise-flat metric: an interior subdivision vertex has six incident triangles, and a vertex in the interior of a seam gets three from each side. At the original vertices, the degrees stay respectively 3, 4 and 5. They have deficits 3, 2 and 1 in units of π/3. There are respectively 4, 6 and 12 such vertices, so all three total deficits are 12.

Now dualize the refined map. It is cubic, with regular hexagonal incidence patches where the primal was flat, and 4 triangles, 6 squares, or 12 pentagons at the corresponding tip sets. At k=1 the three duals are the tetrahedron, cube, and dodecahedron. At arbitrary k this gives actual triangular and hexagonal plane-tiling patches of arbitrarily large size; it is not just a relabeling of three or five symbols. The spherical maps do not remain everywhere regular tilings after refinement.

## Square patches

Subdivide each cube face by a k by k grid and glue along the subdivided edges. The interior and seam vertices have degree four and actual square-tiling patches; the eight corners retain degree three, each losing an angle π/2. The cell counts are V=6k²+2, E=12k², F=6k². The dual is locally the square grid too, with eight triangular defects and all remaining faces quadrilaterals, and specializes at k=1 to the octahedron. Thus one field of square patches has two orientations of the defect ledger: defects on vertices or on faces.

## Cubic Moore point and the degree-two pentagonal link

In the icosahedral family the antipodal map preserves every refinement and acts freely on the sphere. It commutes with cellular duality. The refined dodecahedral dual therefore descends to a projective-plane cellular map with
`V=10k², E=15k², F=5k²+1`;
it has six pentagons and 5k²−5 hexagons. At k=1 this is exactly the dodecahedral antipodal Petersen map, with ten cubic vertices and fifteen marked edges. Each pentagonal face is an actual degree-two five-cycle, attached to the cubic carrier. At k>1 it is still cubic but cannot have diameter two, since a cubic diameter-two graph has at most 1+3+6=10 vertices.

The six pentagons are forced independently of the model. In a closed cubic cellular map with pentagonal/hexagonal faces one has
`f_5 = 6χ`,
by summing face perimeters and Euler's formula. So the same flat hexagonal incidence may close with twelve pentagonal defects on a sphere or six on a projective plane. Forgetting which side of a local lift is tracked would miss this factor two. A flat torus needs none. This is a literal surface construction relating the triangular and hexagonal tilings, the dodecahedron, and the degree-three Moore point. A pentagon on that surface does not identify the entire infinite family of degree-two odd cycles with cubic Moore graphs.

## Limits of the transfer

The first Fermat 5 occurs here as the spherical valence of the icosahedron and as the face length in its dual, and independently labels the projective F₄ chart of the fifteen marks. [Shifted Rule 90](https://github.com/eliottcassidy2000/math/blob/cfc7b4c925ed9b0894b95287ca4e6869da537f25/research/rule90-shifted-three-five-fermat-petersen-clock.md) constructs the fifteen-state cycle on those marks but does not preserve most physical edges. Berggren leg-swap, tournament converse, curvature duality, and antipodal gluing are different involutions on different carriers. It would take a new incidence-preserving map to claim their equality. No deduction of Pollock, the absence of a further Fermat prime, or global Sierpiński minimality is made.

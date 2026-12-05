# K(31) marked knot bar and boundary identification

The second companion uses the same marked Figure-4 satellite splice as the existing K(11) piece, replacing the T(2,11) companion with T(2,31) (16 ideal tetrahedra). The marked cusp chart accepts at subdivision depth 1 and 31 dyadic bits. In the meridian–longitude overlay each of the 14,876 triangles carries its two parent ideal corners and both barycentric addresses. The compact splice has 39,934 tetrahedra. Regina verifies validity, compactness, connectedness, orientability, and one torus boundary.

Attach exactly the previous meridional-collar and P×I recipe. The second H(K) then has 43,760 tetrahedra. Regina again verifies validity, compactness, connectedness and orientability; it has one genus-two boundary. The product S¹×H(K(31)) has exactly 12,602,880 indexed pentachora and 49,680 boundary tetrahedra. The product uses the already verified flag/staircase formula; 3,076 indexed reciprocity checks were repeated on the new input, not a full enumeration of internal faces. The standard 1,440-pentachoron product control still passes.

## Literal reuse of the marked boundary

Add 26,494 to the H(K(11)) tetrahedron address and keep each local corner. This is the boundary map, not an assertion that the interiors are the same. It matches all 920 boundary triangles and all 2,760 directed boundary edge incidences, including the ordered two-corner transfer found by walking around the 3D edge. It carries every listed self cuff and both ribbon end arcs, as well as the complementary longitude arc, to their counterparts. The same map on 3D face flags and the identity circle map identify all 49,680 product boundary tetrahedra. In particular there is no need to solve another boundary meshing problem between these two bar models. The longitude ribbon recipe also transports; this is not a separately triangulated external loop d nor the assembly along seams of the four-holed-sphere core.

Run `python compare_bar_boundaries.py H11marked.json H31marked.json` with both datasets from the companion archive. The `bearing` and `type` fields in its K(31) outputs were relabeled after running unchanged generic construction code, whose status strings initially named K(11). No pairings were altered.

The remaining assembly is the exact core and product/cable blocks, the four marked cap maps to the resulting outer boundary, and binding the detector to that closed board. The finite arithmetic replay in this same directory certifies the specified open tests, not that remaining binding.

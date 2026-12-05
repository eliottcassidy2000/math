# The corner is attached: an exact marked tournament for the filled core O

This is the actual **filled** core from [Section 2 of the Khovanov construction](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Exotic-four-spheres-detected-by-Khovanov-homology-December-4-2026/build/X-geometry.tex#L67), before attaching the four bars. It is not a closed sphere or a detector evaluation.

## The new construction

The previous [swept-hole bundle](https://github.com/eliottcassidy2000/math/tree/f3582e8590bcbab80d7cbbf46bab415a65279c46/05-knowledge/results/four_holed_core_corner_20261205) has 124,704 pentachora. The corner torus was already triangulated, but its two-dimensional overlay did not by itself define the required three-dimensional joining region. Instead of cutting and remeshing the entire corner neighborhood, extract the actual C horizontal boundary, the full-twist mapping torus of the four-holed fiber. Its 19,896 tetrahedra are checked boundary faces of the original bundle, and Regina validates the mapping torus and its four torus boundaries.

Put an outward collar on this whole horizontal boundary, in two stages. In the first, keep the bottom triangulation unchanged and extend the exact corner-torus refinement throughout the top by carrying edge subdivisions into triangular faces, then into tetrahedra. Each tetrahedral prism uses the compatible face triangulations: an unchanged prism uses the staircase, and a changed prism is coned from its center. In the second collar, use the refined top crossed with an interval. The q torus crossed with that interval is the attachment region. Enlarging the horizontal boundary by a collar merely moves the corner onto an isotopic copy in the smooth/PL construction; the path framing and torus parameters come along by the collar projection. This is why replacing the global remesh by a collar is legitimate.

Reorder the refined solid torus vertices by the common overlay IDs before taking its product with the interval. The attaching regions then share **all 5,700 tetrahedra literally**. Check every paired facet and verify that each is now incident to exactly two pentachora, not boundary. No other face is prescribed as part of the attachment. The filled complex has **367,125 pentachora** and **102,103 boundary tetrahedra** in one connected boundary; Regina validates the complete connected orientable triangulation. The four piece counts are 124,704 (old core), 115,817 (first collar), 114,052 (second collar), and 12,552 (filling).

There is a literal meridian disk, represented by **57 triangles**, and its **51-edge boundary walk** has signed winding \((3,1)\) in the old marked basis \((q\text{ meridian},\text{co-moving }C\text{ time})\). The lift development checks the winding from actual boundary-edge increments. The disk is counted in the joined facet list, not only in the unattached filling. This kills the intended \(x_7+2x_0=t+3\mu\), rather than \(t+\mu\) or a homology-equivalent unmarked curve. In abelian notation the corner relation is \(x_5+y+3x=0\), as in the paper.

## A tournament that decodes exactly

Use two marked banks: one for the first two sorted vertex IDs of a pentachoron, one for the remaining three. In each bank use an arbitrary fixed transitive order; between banks point all arcs from the triples to the pairs except for the actual facet incidences. Thus this specifies an ordinary *complete* tournament with marking, even though its default arrows need not be stored. There are **50,122 pair-bank vertices**, **161,691 triple-bank vertices**, and **367,125 reverse cross-bank arcs**, one for every facet. The decoder recovers all and only the original facets. The exact attaching region and meridian disk/walk travel as separate marks. The SHA-256 of the sorted decoded facet list is `638572eec652e9f49d1a2209beb4bda75ecaabd2c85cfd799dc3bb8c5fdaa499`.

The next required operation is to mark the **eight actual seam regions and eleven slot tori** on this boundary and give their relative PL maps to the already-built [knot bars](https://github.com/eliottcassidy2000/math/tree/7e10a32337da588ea888e52826a874eec3fe2124/05-knowledge/results/explicit_khovanov_pin_11_31_20261205) and [bars 45 and 67](https://github.com/eliottcassidy2000/math/tree/0436fbe3481f325551902bc9dbbee9696dadfea9/05-knowledge/results/marked_bars_45_67_20261205), retaining the exact section twists. The filled core alone cannot be labelled a closed exotic example. The smooth detector requires the later identification of the **same** marked closed manifold and the polygon-0 cap.

Replay in the companion archive:
```
PYTHONPATH=<site-with-regina> python core_extended.py core_extended_out
PYTHONPATH=<site-with-regina> python corner_fill_witness.py core_extended_out/unfilled_core.json
PYTHONPATH=<site-with-regina> python attach_actual_corner.py core_extended_out/unfilled_core.json core_extended_out/corner_fill.json core_extended_out
python core_board.py core_extended_out/core_O_filled.json core_extended_out/marked_tournament.json
```
The archive carries required imports from prior stages. The leading move in the workflow is to preserve the already verified core coordinates and add transition pieces instead of rebuilding the whole triangulation when two interfaces disagree.

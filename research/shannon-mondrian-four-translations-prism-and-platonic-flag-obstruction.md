# Translation seam in three dimensions: regular prisms inherit the exact four-vector classification; Platonic solids do not

This extends the user's [regular-polygon four-translations manuscript](https://github.com/kanicoro0/regular-polygon-four-translations/blob/main/paper/main.tex), [Euler's Mondrian–Petersen curvature distinction](https://github.com/eliottcassidy2000/math/blob/d7eaa6cbcf4ad0eb18b0f2c829547bcc7955746b/research/euler-mondrian-four-translations-petersen-curvature.md), and [Heraclitus's marked equal-area lattice obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/cceaab5b80ddd0a345f003e754620c3c6704fbd3/concepts/tiling-geometry/equal-area-three-tilings-no-common-period.md).

Use finite polyhedral pieces (disconnected pieces permitted) and translations only. The linked planar manuscript is an unrefereed result; the prism extension below uses its planar endpoint lemmas explicitly. The Platonic obstruction is independent and elementary.

## 1. Vertical flag transport reproduces the planar endpoint tensor exactly

Given a horizontal line direction d, keep every oriented facet of a polyhedron whose plane is parallel to span(d,z), where z is the fixed vertical direction. Orient its polygonal boundary by its actual outward normal. For each exactly vertical directed edge a→b in that boundary, keep its signed vertical displacement times f(π(a)), π the horizontal projection:
    U_d(K,f) = Σ_(vertical facets in direction d) Σ_(vertical edges a→b) (b_z−a_z) f(π(a)).
No integration of a discontinuous rational-linear form is involved; this is a finite flag sum. Subdividing a vertical segment telescopes because its horizontal projection is constant. Refining coplanar facet polygons cancels interior edges with opposite orientations. Across a polyhedral dissection, internal facets with opposite outward normals cancel too. Thus U is additive independently of the chosen polyhedral triangulation, just as the planar endpoint sum is additive.

If all translation differences belong to a vector space D, let V=span_Q π(D). For f(x)=F([x])G([x]) with rational-linear F,G on the horizontal quotient by V, U is unchanged under the translations' differences: vertical displacement is unchanged, and f is unchanged on translated projected endpoints. Normalize the first translation to zero, exactly as in the manuscript.

For a right prism K=P×[0,h], a side rectangle along the CCW base edge a→b has its two vertical edges at a,b with opposite signed vertical displacements. Its contribution is h(f(b)−f(a)). Hence
    U_d(P×[0,h],f) = −h T_d(P,f),
where T_d is the planar quadratic endpoint sum from the manuscript.

**Prism extension.** Consider right regular m-gonal and n-gonal prisms of equal positive height, equal volume, and parallel axes, with arbitrary centers and base orientations; m≠n. They admit a dissection by at most four distinct translations (including arbitrary vertical displacement components) iff {m,n}={4,6}, and that pair requires exactly four.

Proof: the signed area of facets in each unoriented horizontal normal direction is additive and translation-invariant. For equal-height prisms this is h times the planar signed edge-length invariant, so the odd-side obstruction follows as in the planar paper. The vertical flag formula then forces equality of every planar quadratic endpoint sum in the projected translation quotient. Its rational dimension is ≤q−1 even if the actual translations have nonzero vertical components. All the planar rational-span lower bounds therefore apply verbatim: q≤4 excludes all distinct even pairs except square/hexagon, and that pair forces dimension≥3, q≥4. Attainment is by extruding the planar four-translation dissection to the common height (take each translation with zero vertical component). This is not merely a horizontal-slicing argument; it excludes arbitrary nonhorizontal vectors too.

The statement does not compare prisms with different heights or nonparallel axes. Nor does it assert a rigid-motion or general measurable-set dissection classification.

## 2. The five Platonic solids are pairwise inequidecomposable by translations

A simple flag invariant is enough, regardless of how many different translations are allowed.

For an unoriented normal line n, define A_n(K) as the total area of facets with outward normal +n minus that with outward normal −n (choose one unit representative n). This is additive and translation invariant. A regular tetrahedron has four distinct unpaired normal lines with nonzero A_n, but each of the four other regular Platonic solids is centrally symmetric and has A_n=0 identically. So the tetrahedron cannot be translationally equidecomposed into any other Platonic type.

For each unoriented normal line n and line direction d perpendicular to n, define the vector flag sum
    E_(n,d)(K) = Σ_(facets normal ±n) Σ_(oriented boundary edges ||d) (b−a).
Orient every facet boundary by its actual outward unit normal. Subdivision tessellates and telescopes, and internal facets cancel with opposite orientations; hence E is additive and translation invariant.

In a centrally symmetric solid, opposite facets contribute **twice**, not zero, to this edge vector: central reflection reverses each vector, and its orientation relative to the outward normal also reverses, cancelling the two signs. For a centrally symmetric facet such as a square the internal opposite edges already cancel. Thus E vanishes for a cube.

For triangular or pentagonal regular facets, no two edges are parallel, so the relevant direction of each edge gives nonzero E. The number of unoriented normal lines with a nonzero E at some d is exactly half the face count. This gives distinct values:
    cube: 0;
    octahedron: 4;
    dodecahedron: 6;
    icosahedron: 10.
The invariant is orientation-relative, but the number of such normal lines is unchanged by any choice of placement. No two different labels in this list can have identical E. Together with the tetrahedron area test this proves the pairwise obstruction for all five regular Platonic types, at every positive volume.

This is the precise planar-to-solid split: centrally symmetric *polygons* can cancel first-order length invariants and require quadratic endpoint tests; centrally symmetric *solids* may still have odd-sided facets, which survive the next translation-invariant flag. The cube is unique among the five because both the solid and its faces are centrally symmetric. The planar square and hexagon can share a finite four-translation seam, their prisms retain it, but closing into distinct regular Platonic types does not.

## 3. Structural links rather than numerical identifications

The [perfect Mondrian hexagon](https://github.com/FreemanSlaughter/perfect-mondrian/tree/main/hexagon) uses affine geometry, which need not preserve oriented flag vectors. This theorem explains why equal-area shape rearrangement and exact translation-only transport are distinct. The [Petersen contraction archive](https://github.com/eliottcassidy2000/math/blob/main/research/geodesic-rotation-parity-tournament-hypergraph-memory-atlas.md) keeps named boundary cycles when a surface closes; the angular-defect calculation gives the twelve pentagon law and the dodecahedral antipodal Petersen quotient. The [Tate cyclic exterior rank](https://github.com/eliottcassidy2000/math/blob/6e91d52046f68197fe38f65a91958e40f1465aa6/research/shannon-tate-swap-cyclic-odd-tournament-exterior-one-eighth.md) is a different marked transport invariant: all local directions cannot be collapsed without paying a rank cost. Flag sums now give a literal three-dimensional additive conservation law for finite pieces.

No assertion about the number of Fermat primes, arithmetic prime runs, or Pollock representations follows solely from these geometric obstructions.

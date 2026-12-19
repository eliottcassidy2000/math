# Mixed stresses can first appear with three charts, on the same affine seam

Extend the [two complete charts on a seam](./absolute-shtuka-stress-gluing-affine-seam.md) from a common ambient span to several, possibly different spans. Let complete charts meet in exactly the same nonempty seam S, with disjoint private vertices. Identify the seam edges and add no other edges. Translate a seam point to the origin, let T be the seam's parallel space of dimension h, let U_i be the span of chart i, and set N_i=U_i∩T^⊥ in the common Euclidean ambient space. Work over the reals, or the rationals with the usual dot product. Write D_S for the affine dependency space of the m named seam vertices.

The stress space of the union modulo the sum of the individual chart stresses is canonically
```
D_S ⊗ ker( ⊕_i N_i  →  Σ_i N_i ),
```
where the arrow adds normal vectors in the ambient space. Its dimension is
```
(m−h−1) · (Σ_i dim N_i − dim Σ_i N_i).
```
With two charts this replaces the shared-ambient factor q−h by dim(N_1∩N_2). With at least three charts, pairwise zero intersections do *not* force the quotient to vanish.

## Proof by named seam loads

Split the coefficients of the common seam edges among the incident charts in any way. In each chart a union stress now leaves a load supported on the seam; these loads sum to zero as ambient vectors at each named vertex. Every chart load is intrinsically equilibrated. Splitting it into its tangential and normal parts along T⊕N_i, the tangential part is an equilibrated load in T, while the normal part belongs to D_S⊗N_i: zero total force and mixed torque give exactly the scalar affine-dependency equations in each normal coordinate.

The complete-chart rigidity calculation in the two-chart note applies intrinsically in each U_i. Hence any equilibrated load in U_i supported on the seam extends to edge coefficients in chart i, with zero load at private vertices. In particular every tuple of normal loads with pointwise sum zero is realized by a union stress. Tangential seam loads, meanwhile, are exactly the loads available on the complete seam. Thus any tangential tuple summing to zero can be removed by redistributing seam coefficients without changing the union: choose representatives for all but the last chart and subtract their sum in the last. After this redistribution a tuple with zero normal part is exactly a sum of individual chart stresses. This proves the quotient and makes it independent of the arbitrary original split.

For r charts, the total stress dimension is the sum of the chart stress dimensions minus (r−1)·binom(m−h,2), plus the mixed dimension above. The subtracted term is the ambiguity of assigning a seam stress to individual charts: private edges are disjoint, and the r seam stresses in a zero sum have one linear sum constraint.

## A literal three-chart obstruction

Glue three planar K4 charts along the collinear points (0,0,0),(1,0,0),(2,0,0), and take their private fourth vertices to be (0,1,0),(0,0,1),(0,1,1). Their normal lines are K e_y, K e_z, K(e_y+e_z). Every paired comparison gives zero mixed stress because its normal lines intersect trivially. All three charts together have one mixed stress: the affine seam dependence (1,−2,1) paired with the relation e_y+e_z−(e_y+e_z)=0 in the direct-sum map. The union has two stress directions, only one of which is inherited from the seam itself.

Thus even keeping every exact pairwise stress quotient can miss a collective normal relation. This is a finite real stress model for named gluing, not a statement about arithmetic height or the original absolute-shtuka object.

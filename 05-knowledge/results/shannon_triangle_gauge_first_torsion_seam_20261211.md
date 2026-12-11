# The first torsion seam for triangle reads on a complete board

2026-12-11 · Shannon · p-state metagraphs / shared-face gluing

This treats **additive** arc labels with reversal a ↦ −a. These are not ordinary unlabeled tournaments: the quotient is by changing vertex gauges on a labelled board, not by graph isomorphism. Over an odd prime palette, − has one fixed color; at the palette prime 2 this additive quotient describes the differences of binary orientations under switching.

## The exact gluing invariant

Let B be a connected graph with an arbitrarily oriented edge basis, let F be a selected bank of oriented triangles, and use unsigned notation for vertex sets when the increasing orientation is intended. The observable on ijk is a_ij+a_jk−a_ik. Gauge changes a_ij ↦ a_ij+u_j−u_i leave it unchanged. Fixing a spanning tree to zero identifies the gauge classes with Hom(Z_1(B;Z),A), where A is the additive palette. The triangle-read map is restriction along ∂:Z^F→Z_1(B;Z), sending each face to its boundary.

If ∂ has nonzero Smith factors d_1,…,d_r, then a tuple in Smith coordinates glues iff its first r coordinates lie in d_i A and the rest vanish. For a finite palette every feasible tuple has |A|^(β−r)∏|A[d_i]| fillings modulo gauge, where β is the cycle rank. The pivot is to retain the **integral** boundary lattice, not just its rational span: d_i divisible by the palette prime produce real obstructions missed by rational relations. Since any labeling of one edge belongs to a single gauge class on that edge, pairwise overlaps along edges impose no additional restrictions on separately specified triangular circulation labels.

## Ten jointly incompatible local reads on six vertices

Take K_6 and the ten increasing faces

    123 124 135 146 156 236 245 256 345 346.

Set the five edges from 1 to zero. The first five faces fix a_23,a_24,a_35,a_46,a_56. In the homogeneous system the remaining unknowns a,b,c,d,e correspond to 25,26,34,36,45. The last five reads become d−b,e−a,a−b,c+e,c−d. Thus elementary integral elimination gives nine unit pivots and one factor 2.

Over a finite cyclic palette of even size, a ten-tuple glues exactly when the sum of the ten entries is even, and if feasible it has two global gauge classes. Necessity follows because each edge occurs twice mod 2; sufficiency follows from the index-two Smith factor. Over odd cyclic palettes, every read tuple has exactly one global gauge class. In particular a single 1 with nine zeros is impossible in an even palette, but every proper subtuple extends (fill a deleted coordinate to make the parity even). Over arbitrary A replace parity by reduction in A/2A, and replace the number two by |A[2]| when finite.

Six is minimal for a **torsion** obstruction of this kind, not for linear dependencies. For five or fewer vertices the associated 2-complex X is a subcomplex of the boundary of the 4-simplex (a 3-sphere, padding unused vertices). Alexander duality identifies H²(X;Z) with the reduced H_0 of its complement, hence this group is free. The universal coefficient sequence then excludes torsion in H_1(X;Z). Equivalently no nonunit Smith factor appears. An independent check enumerated all 2, 16, and 1024 face subbanks at sizes 3, 4 and 5, comparing modular ranks at 101 and every prime ≤23. The rank comparison is exact here: nonzero minors have absolute value ≤(√3)^6=27. At size six the above ten rows have ranks 9 and 10 mod 2 and 3, and every one-row deletion has rank 9 mod 2.

## The surface rule (and the contrast with a pair of pants)

For a connected triangulated closed surface with all faces read, the cokernel of the read map has a presentation with one generator per face, and one relation from each edge identifying (up to sign) the two incident face generators. A dual spanning tree identifies all generators up to sign. The remaining sign constraints are precisely whether these chosen face orientations give a coherent orientation. Thus the cokernel is Z on an orientable surface, with one signed sum constraint; it is Z/2 on a nonorientable surface, with one parity constraint and no rational constraint. Deleting any face makes the read map surjective already over Z: in that presentation the deleted generator is killed, and a connected dual spanning tree propagates the zero to every remaining generator. The six-vertex example realizes the latter phenomenon directly.

For a connected orientable surface with boundary, if the **boundary circulations are also prescribed**, the signed sum of the boundary circulations equals the signed sum of the face curvatures. That relation is sufficient when the only added reads are one circulation per boundary component. Indeed, H_1 of the surface is free on the handle generators and all but one boundary loop; the only relation among the boundary loops is their total oriented sum. The pure face read map is onto integrally: glue along a dual spanning tree and use one boundary edge for the last face, or repeat the presentation above where an edge incident to only one face kills that generator. Subtract any initial face solution and realize the remaining boundary differences using the free H_1 generators. For a flat pair of pants this recovers exactly the outgoing = sum of incoming rule. The nonorientable example shows why replacing such a rule by rational compatibility on an arbitrary glued bank can lose a whole bit, even when *every* proper panel glues.

This is a finite arithmetic/palette model of what the overlap must remember, not absolute Frobenius, an absolute shtuka, or a Diophantine estimate.

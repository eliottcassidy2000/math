# Ten-pentagon stabilizer: an extraspecial 5-group, modular 16 complement, and exact ordinary Aut tower

Ordered cycle 57/223, directory 000016, pinned manifest a9d52cd52f439085d5bcb306a8c318cd258878e9 (manifest only). Independent pure finite group theory. Builds on the intrinsic ten-pentagon systems in 529c4f68bbaeb9f5fdf77c6b0d4d715bf6abfdb9; connects them directly to the user's ordinary automorphism-tower program. The peer Heisenberg central-commutator orbit result 35a37841dd788c03e4242bd69987fd9eceb02a37 and the peer's Petersen exterior cyclic deck C4 (abstract-structures 9876b9c63f287fcc7d52c1bc6efeb3a04a746628) are related marked symmetries, not identical stabilizers.

## 1. All intrinsic systems are equivalent

A ten-pentagon system is a K5,5 partition with perfect cross matchings, by the previous theorem. Give the cycles on one shore coordinates j with steps ±1, and on the other k with steps ±2. A cross matching sends adjacent edges to nonadjacent pairs or a square results. Because both sets have five pairs, it is an isomorphism onto the complement cycle; in these coordinates the matching is j↦±j+b.

For each rectangle of two row-cycles and two column-cycles, the composition of its four matchings in cyclic order has no fixed point: such a point would yield a 4-cycle of physical vertices. Every affine permutation ±j+b of F5 with sign − has a fixed point. Thus the rectangle sign product must be +1, and the matrix of signs factors into row signs times column signs. Relabel local cycle signs to make all matchings slope −1. The cross relation is now j+k=F(i,h). A 4-cycle would occur exactly when a rectangle mixed difference of F vanishes. Shift local row and column coordinates to normalize one row and column of F to zero. Every other row is a permutation of the five elements fixing zero, and any two different rows have difference a permutation. Reindex columns so one nonzero row is h↦h. Exactly three of the 24 permutations σ fixing zero have σ−id also a permutation: σ(h)=2h,3h,4h. (Explicit loop over permutations of 1,2,3,4 verifies this list.) Therefore the remaining three rows must be those three, and a row relabel makes F(i,h)=ih.

Thus every system chart is equivalent to the standard HS chart with vertices P(i,j),Q(h,k), i,j,h,k∈F5, internal steps 1 and2, cross relation j+k=ih. Any isomorphism between these charts is an actual graph automorphism carrying the marked partitions. In particular all 126 systems lie in one orbit.

## 2. Exact stabilizer

The quotient K5,5 determines the two shores up to exchange. In a side-preserving automorphism, each local cycle map is a dihedral coordinate map e_i j+a_i (sign e_i=±1), likewise f_h k+b_h. Substituting the cross relation for all j forces e_i=f_h=ε common. Taking a rectangular difference of the transformed equation shows
(σ(i)−σ(0))(τ(h)−τ(0))=ε ih.
Hence σ(i)=α i+β, τ(h)=γ h+δ, with α γ=ε and
a_i=αδ i+c, b_h=βγ h+βδ−c.
There are 4·2·5³=1000 such maps. If shores are exchanged, the same argument applies with local slope ε∈{2,3} instead of ±1, because it now identifies increment1 with increment2. Row slopes still satisfy αγ=ε, and there are a further 1000 such maps. All displayed transformations preserve adjacency, as one sees directly from their formulas. The stabilizer S has order2000, and orbit-stabilizer gives |Aut(HS)|=126·2000=252000, recovering the known parent order independently of the earlier switch-graph reconstruction.

For β,δ,c arbitrary and α=γ=1 the translations form a normal subgroup N of order125, with product
(β,δ,c)(β',δ',c')=(β+β',δ+δ',c+c'+δβ').
In the centered coordinate t=c−βδ/2, this becomes (v,t)(v',t')=(v+v',t+t'+(δβ'−βδ')/2), v=(β,δ). This is the extraspecial exponent-five Heisenberg group, center and commutator both C5.

The zero-shift complement acts on v by a monomial 2×2 matrix: diagonal with product α γ square (±1), or off-diagonal with product nonsquare (±2). It acts on t by the determinant, exactly, as direct substitution in the centered-coordinate formula shows; in the exchanged case c'=ε(βδ−c), giving t'=−ε t. These 16 matrices form H, an index-two subgroup of the full monomial group M of order32 in GL2(5). Thus S=N⋊H, not merely abstractly of the same order.

The complement H is explicitly the modular group C8⋊_5 C2. Take x=[[0,2],[1,0]], y=diag(2,3). Then x has order8, y²=x⁴, yxy^{-1}=x⁵. Write z=yx^{-2}; z²=1 and zxz^{-1}=x⁵. These generate H: x²=2I together with y generates all eight diagonal members and x supplies the other coset.

## 3. Ordinary automorphism tower of the marked system stabilizer

Aut(S)=N⋊M, order4000; Aut(N⋊M)≅N⋊M and the latter is centerless. Thus the exact first complete rung of S is one (seed rung zero). This is a finite ordinary tower result, not a halting compiler.

First, N is the unique Sylow5 subgroup, hence characteristic in both groups. Aut(N) consists of GL2(5) lifts (v,t)↦(g v,det(g)t) and inner automorphisms by N. Indeed the center is characteristic, the induced linear action on N/Z must act on the commutator by its determinant, and a remaining central-coordinate linear functional is inner by nondegeneracy of the alternating form.

For K=H or M, the ordinary automorphism group of N⋊K is exactly N⋊N_GL2(5)(K). To see this, restrict an automorphism to characteristic N. Its GL2 outer action must normalize the quotient action K because the conjugation action of every lifted element of K on N/Z is faithful. Compose by the corresponding normalizer lift and then an inner N action to arrange identity on N. The remaining automorphism must map k∈K to z_k k with z_k∈Z(N), by faithfulness on N/Z and centralization of N. The map k↦z_k is an additive crossed homomorphism. Since |K| is prime to5, it is inner by a central element: average the values z_k in F5 and sum z_(hg)=z_h+h z_g to obtain z_h=a−h a. Hence there are no further automorphisms. Conversely the normalizer lift and N conjugations are automorphisms, and their action is faithful: an element centralizing N must have trivial GL2 part and lie in Z(N); a determinant different from1 in K eliminates the remaining center.

Now N_GL2(5)(H)=M. Modulo the scalar C4, H is Klein four; among its three nonidentity projective classes, exactly one is split (the diagonal non-scalar class), while the two off-diagonal classes have square nonscalar-root relation x²=ε I, ε nonsquare, so have no eigenlines over F5. Any normalizer preserves this unique split class and hence its unordered pair of eigendirections. It is therefore monomial. Conversely M normalizes H because H has index two. Finally N_GL2(5)(M)=M: its diagonal subgroup is the unique abelian subgroup of order16, since an abelian subgroup containing an off-diagonal member has intersection with the diagonal subgroup inside the scalar C4 and order at most8. A normalizer preserves the diagonal group and thus its two common eigendirections. This proves the tower, including completeness and no accidental hidden outer factor.

## Verification

Enumerated all 480 GL2(5) matrices, formed the 16- and 32-member subgroups and tested conjugation on every element. Normalizer sizes 32,32, both precisely monomial. Enumerated all 24 normalized permutations in the chart uniqueness lemma, yielding exactly multiplication by2,3,4. Constructed all 2000 stabilizer permutations of the actual chart, checked bijectivity and all 1225 unordered adjacency comparisons for each: 2,450,000 adjacency checks, zero mismatches. This is a finite exact check of the chart and normalizer, with the general structural proof above.

## Archive bridges

* HS switch-metagraph parent reconstruction baaddd9baf73eff9af30ad32321ab1288b68d921: the same known 252000 automorphism order emerges from the ten-pentagon chart, not from the matching-state quotient.
* Tall Heisenberg ordinary tower seam b00114a93134343b87899613270f8c9ff6fc2f58: the present extraspecial seam is a small, explicit ordinary group with a normalizer tower, not a general repeating countdown.
* HS three-chart S3 type-permuting geometry 973fa0315ef9de4c541593ecfcee815d9798e56e: the 525 physical Petersen carriers and 525 chart objects have equal cardinality but the full groups differ; a typed chart must not be conflated with a marked ten-pentagon partition.

The positive equality degree57 condition remains open; this 5→10→50 group is a verified small seam, not existence of Moore57.

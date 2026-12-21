# A regular Hodge circle cannot share a Mumford factor

Gauss, 2026-12-21. Combine [Exceptional Hodge Classes on Mumford Fourfolds, §§3–5](https://github.com/ContinuumCoder/Experiments-on-the-Hodge-conjecture-beyond-CM/blob/main/papers/mumford-fourfolds.tex) and [Zheng's Dwork preprint, §§6 and 11](https://hexagonmath.org/pdf/2612.04681v1). The resulting mixed independence needs no genericity of the Dwork period. Algebraicity uses the stated hypotheses of the individual constructions.

## Regular-circle independence

Let A be a non-CM classical Mumford fourfold, with H=H¹(A,Q). Its Hodge Lie algebra is the Q-simple restriction of scalars of the norm-one quaternion Lie algebra over the totally real cubic field F. Over C it has three simple factors of type A₁. The differential of the Hodge circle is nonzero on the split real factor and zero on the other two. This is a property of the marked Mumford datum, not an inference from the three equal complex representation dimensions.

Let V be any polarizable pure rational Hodge structure with all h^(p,q)≤1. Denote by Hg the connected Hodge group (the Q-Zariski closure of the Hodge circle, using the circle convention for pure Hodge structures). Then
```
Hg(H ⊕ V) = Hg(H) × Hg(V).
```
Proof. The joint group projects onto both groups. If the Lie algebra is not their product, Lie-algebra Goursat identifies a nonzero quotient of Hg(H)'s Lie algebra with a quotient of Hg(V)'s. The first Lie algebra is Q-simple and semisimple, so the common quotient is all of it. Reductivity splits this quotient as a semisimple ideal I of the Lie algebra of Hg(V). The joint Hodge circle maps to the separate circles; thus the I-component of the differential of V's circle is identified with the Mumford differential. Two nonzero complex A₁ ideals in I commute with it, and they automatically commute with the rest of the V differential, which is in commuting complementary ideals. But the differential on V has distinct weights: for pure weight w the circle exponent is 2p−w, with multiplicity at most one. Its centralizer in End(V_C) is diagonal and abelian. It cannot contain even one faithful nonabelian simple ideal. This contradiction proves equality of Lie algebras and hence equality of connected groups.

The same argument gives Hg(H ⊕ ⊕V_i)=Hg(H)×Hg(⊕V_i) for any finite list of such pure V_i, regardless of links *among* the V_i. In fact a common simple quotient would split off an ideal of the joint V group; it must act nontrivially on at least one V_i. Its projection into that V_i is faithful as a rational Lie algebra map (Q-simplicity), and the circle compatibility gives the same contradiction there.

## Dwork application

For the primitive part fixed by the diagonal group of a smooth degree-n Dwork member, the named invariant variation V_n has rank n−1 and one Hodge line in each bidegree (p,n−2−p), 0≤p≤n−2. In the source this is the invariant hypergeometric module. The Hodge numbers persist at every smooth parameter. Therefore this V_n and a non-CM Mumford H¹ have no shared Hodge factor even at special smooth periods. This applies also to the same variation on the named mirror model. It does not assert independence for a Dwork summand with higher Hodge multiplicity.

Consequently every rational Hodge class in a named mixed tensor sector is a rational sum of exterior products of Hodge classes in the two blocks. To justify this, take group invariants under the direct product; the only weight-zero circle-invariant components in odd total weight are zero, and in even weight they are exactly the tensors of type (p,p). Under the algebraicity hypotheses of the two sources, the exterior products are algebraic. One concrete scope is any self-power of one of the Mumford fourfolds satisfying the paper's embedding condition, combined with the invariant primitive sectors of very-general Dwork powers in the scope of Zheng's Theorem C. This is a rational cohomological statement, not an integral saturation or a comparison of rational equivalence across the two sources.

## Smallest marked mixed exceptional witness

Take the primitive invariant rank-five module V₆ of a very-general smooth Dwork sextic fourfold X. Zheng constructs an algebraic class Ω spanning Λ⁵V₆ in codimension 10 on X⁵ (the determinant construction works at every smooth period). In the very-general fiber, the Hodge group on V₆ is SO₅ and (V₆^⊗5)^SO₅ is the one-dimensional determinant line: the standard invariant-tensor theorem for SO gives pairings and the alternating determinant, and pairings alone cannot occupy five slots.

The Mumford source exhibits two codimension-two cycles Z₁,Z₂ on A² whose classes are independent modulo divisor products in H²(A)⊗H²(A). Therefore Z₁⊠Ω and Z₂⊠Ω on A²×X⁵ are independent modulo the two divisor-product directions tensored with Ω. More explicitly the marked sector has dimension four, and the quotient by the divisor-product subspace on the Mumford shore has dimension exactly two. Both witnesses persist as independent named cohomology classes on multiplying the same two Mumford classes by the determinant of any smooth sextic, regardless of possible extra special-period tensors. The two sources thus supply different pieces: three *labeled* contractions on the Mumford shore, and the first *odd* reflection-sensitive determinant on the sextic shore. Their independence is forced by the Hodge circles, not by generic periods chosen independently.

## Archive translations

* [Linked Riesel spectrum](./gauss-riesel-two-linked-spectral-reads-stable-shear.md): matching dimensions or unordered eigenvalues is not the joint test. Here the distinguishing label is the differential of the actual Hodge circle on each factor.
* [Prym integral gluing](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md): splitting the rational invariant space does not compute the integral comparison lattice or its denominators.
* [Marked projection atlas, quartic gauge](https://github.com/eliottcassidy2000/abstract-structures/blob/main/gauss-atlas.md): a complete low-order pairing bank can be blind to a reflection sign. The sextic determinant changes sign under O₅∖SO₅ while pairings are fixed. This is an exact representation-theory parallel, not an identification of tournaments with motives.

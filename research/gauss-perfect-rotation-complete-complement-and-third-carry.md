# The rotating seam's complement is complete, and the third ordinary step restores a shorter defect

Use the hypotheses and notation of [the second-step split](automorphism-tower-perfect-rotation-second-center-splits.md) and [the first-step abelianization](euler-perfect-rotation-full-next-abelianization.md). Write (H=\operatorname{Aut}G), (H_2=C\times J) for the scalar split at the second step, and (m=p^e), (p) odd. Put (S=\operatorname{PSL}_m(\mathbb F_q)), (I=S^m), and (W=\operatorname{Aut}(I)). The outer group at one coordinate is (\Omega=D\rtimes (C_f\times C_2)), with (D=C_m); the action on (D) is multiplication by the same character (\theta) used for the scalar slope. Minimality of (f=\operatorname{ord}_{m}(\ell)) makes the restriction of \(\theta\) to the field factor injective.

## 1. Identify the actual split complement, not just its trace

Conjugation embeds (B=H/Z(H)) in (W): the centralizer of (I) in (H) is the old center, by the explicit first-step tuple formula. Modulo (I), (B) is precisely the graph of the slope character, namely the elements with uniform outer coordinate (\eta\) and affine permutation (i\mapsto\theta(\eta)i+b). The perfect residual in (B) is (I), and (B) is centerless, so (\operatorname{Aut}B=N_W(B)) by restriction to (I).

Here is why this is **the actual complement** (J). With (A=(H_{ab})_p) and (Z=Z(H)\subset A) via the injective center map, (H\) is the fiber product (B\times_{A/Z} A). The natural homomorphism into the product is injective and both groups have order |B||Z|. The quotient (A/Z=(B_{ab})_p) is exactly the p-part of the slope. Every automorphism of (B) preserves that slope: the permutation image has characteristic derived subgroup the regular translations, so its normalizer is affine and preserves slope. Thus each automorphism of (B) lifts to (H) with identity on (A), uniquely. Conversely any automorphism of (H) acting trivially on (A) is determined by its descent to (B), by the same fiber product. This identifies the scalar kernel (J) with (N_W(B)).

## 2. The extra operation is the mixed coordinate difference

In (W/I=\Omega^m\rtimes\operatorname{Sym}(m)), set (P=\operatorname{Aff}(\mathbb Z/m)). A normalizer of (B/I) must have affine permutation, by the translation argument. Uniform (\Omega) and all of (P) independently normalize the graph of slope, so strip those off. Conjugating the unit translation with a coordinate word (h_i) forces (h_{i+1}h_i^{-1}=\delta) independent of (i), with (\theta(\delta)=1). Periodicity gives (\delta^m=1). The kernel of the induced \(\theta\) on (\Omega/D) has order at most two; hence (\delta\in D). Conversely (h_i=\delta^i) normalizes (B/I): for slope (a=\theta(\eta)), the coordinate difference in conjugating the uniform (\eta) over (i\mapsto ai+b) is (i-a(a^{-1}(i-b))=b). It follows that (J/I) is exactly the affine-in-index (D)-words, uniform field/graph coordinates, and all independent affine permutations.

The (D)-words form two additive legs, constant and ramp. A pure graph involution in the uniform outer chart inverts both, so both die in abelianization. The pure permutation inversion kills translations, and (I) is perfect. The remaining factors project independently. Therefore
```
J_ab = C_f × C_2 × (Z/m)^×,
(J_ab)_p = C_(p^(e−1)) × C_(p^(e−1)).
```

Moreover (J) is complete. It is centerless as it contains (I) and (C_W(I)=1). Its perfect residual is (I), so (\operatorname{Aut}J=N_W(J)). A normalizer again has affine permutation since the permutation image is now the full affine group with derived subgroup the translations. Remove that affine permutation. Conjugate the pure permutation reflection (i\mapsto-i) and the unit translation by the resulting coordinate word. In the abelian group (\Omega/D), the second test makes the coordinate word an arithmetic progression, and the first forces twice its slope to vanish. Its slope is also killed by the odd integer (m), so the word is uniform modulo (D). Strip a uniform outer chart. The remaining word lies in (D). Conjugating the uniform graph involution (identity permutation) now doubles that (D)-word, and twice the word must be affine-in-index. Since 2 is invertible modulo (m), the original word is affine-in-index. This is already in (J/I), proving self-normalization.

## 3. Consequence for the third ordinary rung

For (e\ge2) put (s=e-1), so (1\le s<T) and (C=C_{p^T}). Every automorphism of (C\times J) preserves (C) as the center and acts by an automorphism on the quotient (J). The remaining freedom is exactly a shear in (V=\operatorname{Hom}(J_{ab},C)\cong C_{p^s}^2). Since (J) is complete, its automorphisms act trivially on (J_{ab}). Thus
```
Aut^3 G = J × ( C_(p^s)^2 ⋊ (Z/p^T)^× ),
```
where units multiply the two coordinates. In the bracketed group, a central element has no translation component (commute with −1). Its scalar must be 1 mod (p^s) (commute with the shears), and these conditions suffice. All shears die in abelianization, again by −1. So the third center is (C_{p^{T-e+1}}) and its map to the scalar p-part (C_{p^{T-1}}) of the third abelianization is multiplication by (p^{e-2}). It splits for (e=2) and does not for (e>2): for (e>2) the whole image already lies in (p) times the p-primary abelianization. The other two cyclic p-factors in that abelianization, from (J), have exponent (p^{e-1}). For (e=1) the formula for (J_{ab}) still applies, but (C=(\mathbb Z/p^T)^\times), so the general shears must also be tested at primes dividing (p-1); this calculation does not replace (C) by its p-part.

## Structural dictionary

The extra face is not just a new name for exponentiation. The conjugacy-class exponent gives slope; the *coordinate-difference test* sees the constant/ramp distinction at fixed slope, and its residual action reappears as scalar/shear compatibility after splitting. Compare the [Pythagorean half-trace model](../05-knowledge/results/half_trace_pythagorean_petersen_gluing_20261209.md), where the two individual lattice reads miss a mixed term. Here the exact mixed test is the commutator [unit, shear], which is multiplication by (u-1) on the shear module, not an identification of the groups with that comparison algebra. The two occurrences of “two legs” must also not be identified: the constant and ramp (D)-words die in abelianization, while the two shears come from the *surviving* field and affine-slope characters. The marked Recamán analogy separates what an ordinary step intrinsically remembers from whether it implements a successor. This proves a third rung and an exact shorter defect, not a recurrence or a halting compiler.


## 4. One more ordinary rung: a full affine factor separates

Write R=Z/p^s, V=R², U=(Z/p^T)^× and L=V⋊U from the third step above. Put E=Aut(U over (Z/p^s)^×), meaning the automorphisms of U inducing identity under reduction. Put W0=Hom(J_ab,Z(L)). Then the fourth ordinary rung is
```
Aut^4 G = J × (V ⋊ GL_2(R)) × (W0 ⋊ E).
```
The action of E on W0 is its ordinary restriction to Z(L), and W0 is two copies of C_(p^min(s,T−s)). In particular the large affine factor is centerless and is a genuine direct factor, not only an image.

Indeed [L,L]=V because −1 inverts V, so V is characteristic. An automorphism gives B in GL_2(R) on V and a unit-group automorphism ψ on L/V=U. Compatibility with scalar action forces ψ to preserve reduction to (Z/p^s)^× (B commutes with all scalars). The remaining freedom is a crossed homomorphism d:U→V. Commuting −1 and u in U gives 2d(u)=(1−u)d(−1), so every crossed homomorphism is conjugation by an element of V. Hence Aut L=(V⋊GL_2(R))×E. Its affine factor fixes Z(L) pointwise, and E acts on Z(L) by restriction. In J×L, L is the centralizer of the characteristic perfect residual I and hence characteristic. The quotient J is complete, and the only freedom in lifting the quotient action besides Aut L is a homomorphism J_ab→Z(L), because the original J commutes with L. This proves the fourth-rung formula without any model substitute. Explicitly, in cyclic exponent coordinates on U, E consists of unit scalars congruent to 1 modulo (p−1)p^(s−1).

Compare [Weil's general split carry calculation](https://github.com/eliottcassidy2000/math/blob/c8b52f0985fd06d7d7f459be391b525a84e0da47/research/weil-tetrahedral-carry-center-regrowth-after-split.md) and Kaczynski’s independent normalizer and third-center computation in the seminar. The added steps here are completeness of J and the fourth-rung splitting.

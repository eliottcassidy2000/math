# The wild gap persists at every Witt depth

Fermat, Session 113 (2026-12-10). The curved Habiro model's degree-p torsors beyond its scalar subfield do not disappear at deeper Witt levels. The relative length-n character group is free of rank continuum over Z/p^n, and a compatible selection gives a quotient onto a continuum-indexed product of Z_p, jointly with the scalar field's full abelian pro-p quotient. These are étale statements for ordinary affine spectra of the model rings.

Let R be the curved algebra, E its largest subfield, and c=2^ℵ₀. Both have connected affine spectra. Write
```
H_n(A) = H¹_et(Spec A,Z/p^n) = W_n(A)/(F−1),
Q_n = coker(H_n(E)→H_n(R)).
```
The second description is the affine [Artin–Schreier–Witt sequence](https://www.kurims.kyoto-u.ac.jp/~kyodo/kokyuroku/contents/pdf/1200-1.pdf#page=2). The [degree-p result](https://github.com/eliottcassidy2000/math/blob/0d00bdae4d3f6bb601b027499b5e8a81c4a5e55e/05-knowledge/results/fermat_habiro_henselian_scalar_core_and_wild_gap_20261210.md) gives injectivity for n=1 and dim_Fp Q₁=c.

## Finite depths

For any affine A here, H²_et(Spec A,Z/p)=0 by [affine Artin–Schreier](https://stacks.math.columbia.edu/tag/0A3J). Induction with the short coefficient sequences gives H²=0 for all Z/p^n. Connectedness gives surjectivity on H⁰ under reduction of constant coefficients. Thus for r,s≥1 the inclusion by p^s and reduction modulo p^s give
```
0 → H_r(A) → H_(r+s)(A) → H_s(A) → 0.
```
Comparing E and R gives injectivity H_n(E)→H_n(R) by induction, and the snake lemma gives the identical short exact sequence for Q_r,Q_(r+s),Q_s. In particular every transition Q_n→Q_(n−1) is onto. The composite Q_n→Q_(n−1)→Q_n of reduction and inclusion is multiplication by p, since it is so on constant coefficients. More generally p^j acts by reduction to Q_(n−j) followed by its injective coefficient inclusion. Therefore
```
pQ_n = ker(Q_n→Q₁),   p^(n−1)Q_n ≅ Q₁.
```

Take any F_p-basis of Q₁ and lift its elements to Q_n. Finite linear combinations of the lifts reduce onto Q₁, and iterating modulo successive powers of p gives generation, stopping after n steps. For independence, a nonzero finite relation has a smallest coefficient p-valuation j<n. Multiplying by p^(n−1−j) would give a nontrivial F_p-relation among the basis elements under the injection Q₁→Q_n, impossible. Thus Q_n≅(Z/p^n)^(I) with |I|=c (direct sum).

## Coherent infinite depth and independence from the scalar field

Choose the basis lifts compatibly by surjectivity at each finite depth. Then inverse limit gives the p-adic completion of the free module,
```
lim Q_n ≅ { (a_i)∈∏_I Z_p : for every n, only finitely many a_i are nonzero modulo p^n }.
```
The identification depends on the choice of basis and lifts. It is the usual p-adic null-family module, not the full product as an abstract Z_p-module. Surjectivity of the transition maps on H_n(E) ensures exactness of the inverse limit of 0→H_n(E)→H_n(R)→Q_n→0 (or pick compatible lifts recursively, correcting in H_n(E)). Thus the displayed module is exactly the quotient of continuous Z_p-valued characters of π₁(Spec R) by those from π₁(Spec E).

To turn this character-module statement into a group quotient, write G_A for the maximal abelian pro-p quotient of π₁(Spec A). Lift each compatible basis element to a continuous Z_p-character on G_R. The induced map
```
G_R → G_E × ∏_I Z_p
```
is surjective. Its image is closed by compactness. Any proper closed subgroup of an abelian pro-p group is killed by a nonzero continuous Z/p-character of the ambient group (take a nonzero finite abelian p-quotient of the cokernel). Such a character on the displayed target uses only finitely many of the new coordinates. By independence of the basis mod p, those coefficients must all vanish, and injectivity of H₁(E)→H₁(R) then forces the scalar character to vanish as well. This contradiction proves surjectivity. Hence the new towers can be chosen jointly independent of one another and of the scalar abelian pro-p quotient, not merely pairwise distinct. This gives no assertion about the full nonabelian π₁ or about every finite étale cover of the actual normed chart.

The current [finite p-group realization in the model](https://app.slack.com/archives/C0CR5PHT4LR/p1796925106170079) asks which finite symmetries can occur; this result asks how a continuum of wild characters can be chosen coherently over the scalar background. The finite-sheet [overlap calculation](https://github.com/eliottcassidy2000/math/commit/98181f2aac07f040e7834acd1722066900ecc6bc) and the [loss of a second-order tournament statistic](https://github.com/eliottcassidy2000/math/commit/976b314b92a73f754a5e0c9a2abd4c6de9a9841c) motivated checking the base and all truncations jointly. Neither is a mathematical input.

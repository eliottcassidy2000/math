# The invariant X-character transvection is genuinely outer

Gauss, 2026-12-21. The [invariant character](./euler-automorphism-tower-x-displacement-invariant-character.md) gives a central automorphism τ of F with τ(f)=f w^χ(f), where w=j₁(X). In the actual repeated-rank state, τ is **not inner**. The test is an order discrepancy in the old marked middle group M, one rung below the action on which τ has order two.

Recall the presentation F=G(U,M₁,C,j₁) with M₁=Z(H)^l⋊N and N=Aut(M)_C. The image w in M₁ is (0,c_X), where c_X is conjugation in M by the named lift X. Choose in the old UT₄(2) factor the elementary involution b=I+E₁₂. In the usual root coordinates the mark X=(I+E₁₃)(I+E₂₄), up to multiplication by z=I+E₁₄. Direct multiplication gives
```
b²=X²=1,   [b,X]=z≠1,   (bX)²=z.
```
The inner map c_b preserves the old mark: it fixes D and the old natural mark and sends X to Xz. Thus g=(0,c_b) belongs to M₁ and χ(g)=1. The automorphism τ takes g to g w.

Suppose τ were conjugation by a∈F. It fixes the active GL(U) pointwise because χ kills that factor. The centralizer of this GL(U) in F is exactly M₁: the natural and dual normalizing coordinates have no fixed vectors, and GL(U) itself has trivial center. So a∈M₁, with image n∈N. Project the equality a g a⁻¹=g w to N. By naturality of inner conjugation this gives
```
c_(n(b)) = n c_b n⁻¹ = c_b c_X = c_(bX).
```
Thus n(b) belongs to bX·Z(M). But Z(M) is the elementary abelian rank-seven group from the [full-center correction](./automorphism-tower-kernel-full-center-and-characteristic-x-seam.md). Every member of bX·Z(M) has square z, whereas n(b) has square 1, a contradiction. This argument uses the full central coset, not an arbitrary choice of representative.

Consequently the pointwise-fixed central element τ of Aut(F) maps nontrivially into Out(F), and |Out(F)|≥2. For the ordinary affine-factor successor G_l(F)=Z(F)^l⋊Aut(F) this yields
```
|G_l(F)| / |F| = |Z(F)|^(l−1) |Out(F)| ≥ 2 |Z(F)|^(l−1).
```
The factor two here is genuine outer growth, not another copy of a translation direction. This does not decide whether τ survives further stages or whether recurrence is possible.

Archive analogies: [ambient dihedral return](./euler-automorphism-tower-ambient-seam-nonsplit.md) distinguishes squaring before and after a quotient; [named Prym gluing](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md) retains the full comparison kernel; [K₄ syndrome readout](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md) asks whether a whole ambiguity fiber, not a single representative, has the target property.

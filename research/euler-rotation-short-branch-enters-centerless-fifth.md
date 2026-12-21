# The short branch of the rotating perfect-core tower enters the centerless regime at rung five

Let G=G_(T,e) be the minimal-field perfect rotation seed at odd p. Put s=e−1≥2 and suppose s+1≤T<2s. From the [fourth-rung computation](euler-fourth-rotation-carry-sharp-phase-boundary.md),
```
Aut^4 G = B × C,
B = J × AGL₂(Z/p^s),   C = (C_(p^a))³,   a=T−s.
```
Here B is centerless. The affine part is centerless since −1 fixes no nonzero translation and the linear part acts faithfully on the translation group. The centerless J already has (J_ab)_p ≅ (C_(p^s))² from the [ramp normalizer computation](automorphism-tower-perfect-rotation-fourth-ramp-and-third-center.md).

**General criterion.** Let B be any finite centerless group and C any abelian p-group at odd p. If the exponent of (B_ab)_p is at least the exponent of C, then Aut(B×C) is centerless. No completeness assumption on B is needed.

Indeed C is the center, so every automorphism of B×C is triangular, with diagonal (β,γ)∈Aut(B)×Aut(C) and a central shear f∈Hom(B_ab,C). Both diagonal projections are onto. A central element has β∈Z(Aut B)=1: an automorphism central in Aut B commutes with all inner conjugations, so sends every b to b modulo Z(B), hence fixes b. Commuting with inversion on the C shore kills f, since its order is odd. The remaining automorphism γ must fix the image of every homomorphism B_ab→C pointwise. A cyclic summand of (B_ab)_p at least as long as the longest summand of C can map its generator to any element of C. The union of those images is all of C, forcing γ=1.

In the short branch a<s and J already supplies cyclic summands of length s. Thus Aut^5 G is centerless, and none of rungs 0–4 are centerless (the preceding explicit center formulas are all nonzero). This is the **first** centerless rung, not necessarily the first complete group: the remaining finite centerless tower does terminate by [Wielandt's theorem, as presented by Thomas](https://sites.math.rutgers.edu/~sthomas/tower.pdf). The tall branch T≥2s is excluded: its fourth carry has central commutator digits and is not a split abelian center of this form.

This gives a genuine accepting family for the proposed halting encoder, not a universal compiler. Two independent scalar directions create the third-rung shears; counterintuitively only one sufficiently long direction from the same centerless companion is needed to erase *all three* short fourth-rung center rails. The fourth mixed test is collective: every scalar is witnessed somewhere in the full family of named shears, even though no particular scalar shear is part of the center.

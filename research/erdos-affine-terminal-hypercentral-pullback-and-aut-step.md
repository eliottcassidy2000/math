# Ordinary Aut on the solvable corridor into AGL(1,p)

This follows the [prime circulant tournament exit](erdos-cm-torsion-tournament-rotation-and-aut-terminal-spectrum.md) and uses [Riemann's hypercentral residual lemma](https://github.com/eliottcassidy2000/math/blob/b4f05fd3055553804de08c868ca73e5466cb24b5/research/riemann-tower-nonperfect-quotient-outer-action-fence.md) in the cyclic, rather than perfect, residual case. Let p be odd and E=AGL(1,p).

**Corridor.** Every nonnilpotent finite G whose ordinary Aut tower reaches E can be written
```
G = C_p ⋊_rho B,  B finite nilpotent,  1 ≠ rho(B) ≤ F_p^×.
```
This is a necessary form, not an assertion that every such group reaches E. For every G of that form there is an exact one-step formula
```
Aut(G) ≅ E × Aut(B; rho),   Aut(B; rho)={β∈Aut(B): rho∘β=rho}.
```

To prove the necessity, compose the inner maps into E. Each image is subnormal in the next image (take images of the normal inner group at each step); the kernel, killed in finitely many central steps, lies in U=Z∞(G). The centerless quotient G/U of a nonnilpotent G is nontrivial and nonnilpotent. It is a quotient of the subnormal image in E. Any nonnilpotent subgroup of E contains the full translation subgroup C_p: otherwise it injects into the cyclic multiplier group. Any such subgroup has form C_p⋊C_d and is centerless, with every nontrivial normal subgroup containing C_p (commute an element of nontrivial multiplier with translations). Consequently its only nonnilpotent quotient is itself. This identifies G/U with C_p⋊C_d, d>1.

Let L=γ∞(G). The cited residual lemma gives [L,U]=1, so L is a central extension of the residual C_p of G/U. Thus L is abelian. The G-action on L factors through G/(LU)=C_d since both L and U centralize it. For a generator τ of that action, [L,G]=L says τ−1 is surjective, hence injective. On L∩U the same operator is nilpotent, since each commutator moves one term down the upper central series. Its restriction is also injective, so L∩U=1. Hence L=C_p. Now B=G/L is nilpotent. For a lift g of a generator of the cyclic complement in G/U, we have G=L·(U⟨g⟩). Any element of L∩U⟨g⟩ projects in G/U to both its translation group and its complement, so lies in L∩U=1. This gives the claimed semidirect product.

For the Aut formula, L is characteristic as γ∞(G). Every automorphism induces α∈F_p^× on L and β∈Aut(B), and the faithful scalar action at the image of rho forces rhoβ=rho. Conversely these pairs act on the chosen semidirect product. The remaining freedom is a crossed homomorphism B→C_p. On B_p it vanishes by commuting with an element of B_{p′} of nontrivial multiplier. On B_{p′} averaging shows it is a coboundary. Thus all freedom consists of conjugation by translations, giving the displayed direct product.

**Consequence.** Once the first step has occurred in this corridor, each further rung still capable of reaching E must be of the form E×A with A nilpotent. Equivalently the remaining dynamics live in a nilpotent group with a split cyclic quotient:
```
A ↦ Aut(C_(p−1) × A; projection to C_(p−1)).
```
If at any stage A becomes nonnilpotent, γ∞(E×A) has order >p. The original group then cannot belong to this basin by the necessity above. In fact **no nontrivial A can ever hit 1**. The marked stabilizer contains the factorwise copy of Aut(A). If this is trivial, then A is abelian (all inner automorphisms are trivial), and inversion shows A is elementary abelian of exponent at most two. Thus A=1 or C₂. In the latter case the stabilizer still contains a nontrivial shear from the even cyclic factor C_(p−1) to C₂, preserving the projection. This proves a decidability theorem for all nonnilpotent seeds: G hits E iff it is E or its first Aut is E. In the corridor the latter is equivalent to Aut(B;rho)=1, which in particular forces B to be abelian because all inner automorphisms of B preserve rho. This conclusion does not cover inputs that are still nilpotent before they first enter the corridor.

For B=C_(2^r), p=3 and rho the parity map, r=1 already gives S_3, r=2 reaches the fixed abstract type S_3×C_2 with a nontrivial center, and r=3 reaches S_3×C_2² and then S_3×AGL(2,2)=S_3×S_4, which cannot return. The second group operation is precisely where the marked rule and the unmarked rule diverge.

# Exact finite catalog for the last stationary-quotient step

[The stationary-quotient reduction](https://github.com/eliottcassidy2000/math/blob/cef2a77e3946bb5cfb027d30ae6215cf6e5a8a26/research/automorphism-tower-fixed-socle-terminal-marked-quotient-kernel-reduction.md) leaves a precise last-step problem. Fix a finite group H, and let π:B→H be a surjection of finite groups. Write Aut_π(B) for automorphisms inducing the identity on the named quotient H. The following completely classifies when Aut_π(B)=1, without assuming the kernel was central or cyclic.

**Theorem.** Let M be the part of the Schur multiplier M(H) on primes not dividing |H_ab|. Up to isomorphism over the identity of H (with kernel names forgotten), the possibilities are indexed by
1. one subgroup L≤M, giving kernel M/L and the extension whose multiplier map is the quotient map; or
2. if |H_ab| is odd, one subgroup L of the odd part M_odd, giving kernel (M_odd/L)×C2 and the same kind of extension with a split extra C2.

In particular the exact number is #Sub(M)+1_(|H_ab| odd)·#Sub(M_odd), and the kernel order is bounded by 2|M|. For H perfect, there is one unsplit possibility per kernel of a multiplier quotient, plus the optional unused binary coordinate when that quotient is odd-order. No torsion exponent can be hidden arbitrarily deep in this last step.

## Rigidity proof

If Aut_π(B)=1, conjugation by every element of K=ker π is trivial, so K≤Z(B). For a central extension the exact restriction sequence is
```
1 → Hom(H_ab,K) → Aut_π(B) → Stab_Aut(K)([c]) → 1 .
```
Choose a section and write its cocycle c: an automorphism above the identity is a coefficient automorphism and a 1-cochain whose coboundary compensates its change to c. In the kernel of coefficient restriction the cochain is a homomorphism. This also proves surjectivity onto the stated stabilizer. The first group is trivial exactly when |H_ab| and |K| are coprime. In this case the universal coefficient sequence has zero Ext term, so H²(H,K) is naturally Hom(M(H),K). Thus the second test is that the pointwise fixer in Aut(K) of the multiplier image D is trivial.

For a finite abelian p-group A and a proper subgroup D<A, take a nonzero linear character ℓ:A→F_p vanishing on D. Unless A=C_p, there is a nonzero a∈A[p] with ℓ(a)=0: if A has rank ≥2 use dimension; if cyclic of exponent >p then ℓ vanishes on all of A[p]. Then x↦x+ℓ(x)a is an invertible nonidentity map fixing D (the added map squares to zero). For A=C_p and D=0, the fixer is nontrivial unless p=2. Conversely the whole group A has trivial pointwise fixer, as does the empty mark on C2. Splitting into characteristic primaries proves that D must fill K, except possibly for a single split C2 primary with zero multiplier image. Classifying surjections from M up to a change of basis of the target is exactly classifying their kernels L. This gives both the formula and the effective finite catalog.

## Use at an actual terminal

Take a characteristic perfect centerless core D₀ in a fixed-socle tower, with accepting action H≤Out(D₀) self-normalizing. In the stationary-image case π(B)=H, the compatible-pair successor has image inside N_Out(D₀)(H)=H, and every h∈H occurs by conjugating by a lift in B. Its kernel is precisely Aut_π(B). Therefore the theorem classifies the **stationary immediate entrances** into that terminal, one step before it, provided the same core-and-action presentation holds. For an allowed simultaneous action on quotient names, a subgroup L must be invariant under the induced action on M(H); this is just precomposition of the multiplier map. It does not classify arrivals with a smaller outer image or earlier steps whose relative kernel is nontrivial.

This tightens the [fixed-quotient cohomology budget](https://github.com/eliottcassidy2000/math/blob/1768ac9ee624646a4b0947eee4d8afa9a0b32314/research/automorphism-tower-stationary-central-kernel-cohomology-budget.md) in the special case of actual kernel extinction. The rank-one shear is the same distinction as the [Ferrers saturation test](https://github.com/eliottcassidy2000/math/blob/42143ed04d51634de74464568f90e45fbafa7d2b/research/shannon-complete-simple-terminal-noncyclic-multiplier-mark-saturation.md): a proper mark generally leaves a hidden map. The sole unmarked binary exception also agrees with the [companion terminal calculation](https://github.com/eliottcassidy2000/math/blob/2a2ea3a4e80982738413efc76dc9aa76e9567ad3/research/gauss-swap-wreath-terminal-splitting-and-binary-companion.md).

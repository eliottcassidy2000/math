# Shortest tall rotation: first complete rung exactly seven

For odd p≥5, e=3,T=4 and the minimal-field perfect-core seed, the sixth ordinary group has been determined in [asymmetric module-arrow calculation](automorphism-tower-shortest-tall-carry-outer-agl3.md) and independently in [Shannon's full sixth group](https://github.com/eliottcassidy2000/math/blob/a34d20a7d833c269e08888274803d3eb46ff98b5/research/shannon-shortest-tall-rotation-full-sixth-rung.md). Its first complete rung is **7** (seed rung zero). This is a different proof from the narrow tensor-transpose mechanism.

## 1. Notation and ordinary sixth carry
Set k=F_p, F=AGL₂(k) and E=k³. Let W=k³ be the natural affine F-module, S=sl₃(k) the adjoint F-module. The embedding j:W→S is j(v,z)=U_v−z diag(1,1,−2)/3. Write D₀⊂GL₃(Z/p²) for the lift of F with principal determinant part removed. Its reduction kernel is S and every lift of a nonzero F-translation has p-th power the corresponding nonzero upper shear in S.

The centerless fifth carry is B=(W⊗E)⋊D₀. Its full automorphism group K₀=B⋊(E*⋊GL(E)), proved in the cited notes: a row c∈E* acts by adding j((id⊗c)M) to the S coordinates of the W⊗E module M. Set C=E*. Thus K₀ has a normal class-two exponent-p subgroup N₀ with additive Lie coordinates
```
N₀=S ⊕ M ⊕ C,     [c,m]=j(m(c)).
K₀/N₀=F × GL(E).
```
Here the sole nonzero bracket is between C and M (and its reverse); all S coordinates are central in N₀. The lift D₀×GL(E) of the quotient acts in the indicated natural modules. Its extension cocycle lies in S.

The sixth group is J×A×Q_X, where J and A=AGL₂(Z/p²) are the complete centerless companions, and
```
Q_X=(X⊕Y)⋊(k××K₀),    X=k³, Y=E*.
```
The external scalar group U=k× acts by its natural scalar on both X and Y; K₀ acts trivially on X, and on Y by the dual GL(E) action. We will also need Q_0, the same definition with X=0.

## 2. Characteristic nilpotent kernel and recovery of the quotient legs
The largest normal p-subgroup of K₀ is the preimage of the translations in F: the quotient F×GL(E) has p-core exactly that translation group (GL(E) has trivial p-core). Its elements killed by p are precisely N₀. To see the nontrivial direction, let t be a lift of a nonzero quotient translation, and n∈N₀. In class-two additive coordinates, the product of the p conjugates of n in (nt)^p has linear part the orbit sum, which vanishes on S (unipotent length at most 3), M (length at most 2) and C (fixed). Its bracket correction also vanishes: C is fixed, M changes linearly in the index i, so the sum of brackets for i<j is a fixed vector times sum(j−i)=p(p²−1)/6, divisible by p≥5. Hence (nt)^p=t^p≠1. The same argument applies to Q_X and Q_0, since X,Y are additional commuting exponent-p coordinates on which the quotient translations act trivially. Thus the exponent-p kernel N (N₀ plus these extra coordinates) is characteristic in all three groups.

In N₀ or N, the bracket subgroup [N,N]=j(W) recovers W with faithful quotient F action. The quotient N/Z(N)=M⊕C has alternating bracket into j(W). M is its unique maximal isotropic subspace of dimension 9: if an isotropic subspace has projection of rank r>0 to C, its intersection with M must annihilate that r-space, so its total dimension is at most 3(3−r)+r=9−2r<9. Thus M and the further quotient C are intrinsic. The faithful quotient GL(E) action on C recovers that leg, independently of F.

For any automorphism, the induced maps on F and GL(E) are therefore automorphisms of those respective groups with no cross mixing: their kernels are exactly the kernels of the two characteristic representations. The former is inner since F is complete; the latter is inner since the representation on C is faithful and is the full GL(C), so any intertwining matrix induces an inner automorphism. We may adjust by inner conjugation to fix both quotient projections. In K₀ this fixes its whole quotient. In Q_X and Q_0 the remaining possible quotient action is an automorphism of U with central character twists from the F and GL(E) factors; these will be removed below.

## 3. K₀ is complete
Let an automorphism fix the quotient F×GL(E). The central element −I_E of the GL(E) quotient has an actual order-two lift z in K₀; by coprime conjugacy in the preimage of its order-two subgroup, conjugate the automorphism by N₀ so it fixes z. (The preimage is a semidirect product of a p-group and a group of order two; complements are conjugate.) The centralizer of z is D₀×GL(E), since the minus eigenspace in N₀ is M⊕C and its plus eigenspace is S.

Its restriction to that centralizer fixes the quotient and acts on S by an F-module scalar (End_F S=k). The exact p-th power of translation lifts fixes that scalar to 1. The remaining discrepancy is a cocycle F×GL(E)→S; H¹(F,S)=0 by the previous calculation, while GL(E) acts trivially on S and has no homomorphism to the additive p-group (its abelianization is k×). Thus a further conjugation by S makes the restriction identity on D₀×GL(E).

Now on the characteristic class-two Lie group N₀ the map is k-linear and commutes with F and GL(E). The center S is fixed. The three blocks S,M,C have distinct weights 1,λ,λ⁻¹ under a primitive scalar λ∈GL(E), since p≥5. End_F(W)=k and End_GL(E)(E)=k, so the commuting endomorphisms on M=W⊗E and C=E* are scalars b,c. Preserving [C,M]=j(W) forces bc=1. These scalar maps are already exactly the conjugations by the central scalar bI_E in GL(E), which also fix D₀×GL(E) pointwise. Hence every automorphism of K₀ is inner. It is centerless (as the automorphism group of centerless B), so complete.

## 4. Full Aut of Q_X, and completeness of Q_0
An automorphism of Q_X or Q_0 may now be assumed to fix the quotient F and GL(E) projections. Let u generate U and have its actual order-(p−1) lift. On Z(N)=S⊕X⊕Y, conjugation by u has eigenvalues 1 and a primitive scalar ξ (the latter is present because Y≠0). An automorphism sending u to an element over u^r would conjugate this action to one with unique nonidentity eigenvalue ξ^r, since its difference by N acts trivially on the center. Hence r=1. By coprime conjugacy in the lift of U, adjust by N so it fixes u. Then it preserves X⊕Y (the ξ eigenspace of u on Z(N)) and the centralizer C_Q(u)=U×K₀.

Any remaining twist into U from the F or GL(E) quotient is a character. It vanishes on their derived subgroups. On X⊕Y the SL(E)-invariant subspace is precisely X, since Y is the irreducible dual module. If X≠0 this forces the twist to be trivial: every F and GL(E) element acts identically on X, whereas the twist acts there by its scalar. If X=0, the intertwiner on Y commutes with SL(E), hence is scalar; then a twist of the original GL(E) or F action also must be trivial. Thus the induced quotient action is identity in both cases.

On C_Q(u)=U×K₀ the automorphism is now inner on K₀ since K₀ is complete, with no cross character K₀→U: such a character kills the p-group N₀ and a nontrivial one on the quotient would contradict the preceding twist condition. Adjust by an inner K₀ automorphism. The remaining automorphism fixes U×K₀ pointwise and acts on X⊕Y by a matrix commuting with the entire action. The only such matrices are arbitrary GL(X) and a common scalar on Y (the two modules are nonisomorphic and the dual GL(E) module is irreducible). All of these maps extend.

Therefore, for X=k³,
```
Aut Q_X = (X⊕Y)⋊(GL(X) × U_Y × K₀)
         = AGL₃(k) × Q_0.
```
The old common U scalar is internal to the independent two linear factors. For X=0 the only remaining scalar on Y is already an inner conjugation by U; consequently Q_0 is complete. AGL₃(k) is complete by its characteristic largest normal p-subgroup of translations, faithful linear quotient, and principal cocycle calculation at −I.

## 5. No new direct-factor permutations: exact first complete rung
We record why the decomposition into companions used at this last step does not permit a hidden exchange. Q_X and Q_0 are directly indecomposable. If one is A₁×A₂, its intrinsic N decomposes as N∩A₁×N∩A₂, since it was exactly the elements killed by p in the p-core. The centerless F and projective GL(E) quotient legs must each lie entirely in one factor's image (they are directly indecomposable). If those legs were in different factors, the actions of their perfect subgroups on M⊂N/Z(N) would have zero mixed augmentation: any (g−1)(h−1) from the two different direct factors acts as zero. In fact on W⊗E choose an SL₂ nonidentity acting on the first tensor leg and an SL(E) nonidentity on the second; their mixed augmentation is nonzero. Both legs therefore lie in the same factor. The other factor projects only into the abelian scalar quotient. It centralizes the perfect residual of the whole group. In Q_0 that centralizer is trivial: its quotient projection would be scalar on GL(E) and U, and to centralize the perfect-residual actions on M,C,Y both scalars must be 1; a remaining element of N fixed by SL(E) lies in Z(N), and the invariants of F' on S and SL(E) on Y are zero. In Q_X the same computation leaves only X in this centralizer (as in Euler's [intrinsic sixth-bank calculation](https://github.com/eliottcassidy2000/math/blob/d51ed8bf08e911d91316cacc6ac11d7224351057/research/euler-tall-sixth-perfect-residual-centralizer.md)). Any direct factor contained in this abelian X would be central, impossible since Q_X centerless. This proves indecomposability.

These factors cannot be isomorphic to J or A: the large simple core distinguishes J, and Q_X and Q_0 have both the PSL₂(k) and PSL₃(k) composition types, whereas A has only PSL₂(k), and the new AGL₃(k) only PSL₃(k). All companions are centerless, directly indecomposable, and pairwise distinct (AGL₂(Z/p²) and AGL₃(k) distinct as well), so automorphisms cannot permute them or cross-shear between them. It follows that
```
Aut⁷ G = J × AGL₂(Z/p²) × AGL₃(k) × Q_0
```
is a product of distinct complete groups and is complete. Rung six is not complete because independent non-scalar GL(X) changes are outer; earlier rungs have nontrivial center. Thus the exact first complete rung of the shortest tall boundary is seven for all p≥5.

The hidden fourth-operation picture is now explicit: the directed one-way map W→S fixes a nonzero p² lift, the intrinsic bracket M×C locks the two legs together, and the scalar-only bank finally becomes a full affine factor. The Pythagorean/tournament mixed relation rules out a transpose between the two banks, so this is a structurally different path to the same completion time as the narrow branch.

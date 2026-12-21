# The nine-point ternary wreath tournament first reaches a complete group at rung nine

Start with G₀=C₃ wr C₃, the ordinary automorphism group of the nine-point tournament of three directed-triangle fibres. Iterate G_{r+1}=Aut(G_r) without marks. The [seventh rung](https://github.com/eliottcassidy2000/math/blob/f44af60dbb85c46889e43c1334d7029e22c2446f/research/gauss-ternary-wreath-seventh-rung-module.md) is C₂³×K×J, with K complete of order 432. The first centerless rung is **eight**, and the first complete rung is **nine**. Thus this tower stabilizes: it does not give an infinite centered tower or a Collatz/halting encoding.

Let F=F₂, L=GL₄(F), B=GL₃(F), W=F⁴, U=F³. Put Q=End(W)/⟨I⟩, and J=(Q ⊕ (W⊗U))⋊(L×B), with B trivial on Q. Let C=Z¹(B,U) with its conjugation action of B on coefficients and arguments. Then C is a nonsplit four-dimensional extension of a trivial line by U. The last two distinct rungs are
```
G₈ = K × J × ((F³ ⊗ U) ⋊ B),
G₉ = K × J × ((C ⊗ U) ⋊ (B × B)).
```
In the expression for G₈, the first F³ factor is a trivial multiplicity space; at rung nine its basis-change group gives the second B. In the expression for G₉, the two factors respectively act on C and U. The orders are 16,891,673,640,376,656,199,680 and 22,702,409,372,666,225,932,369,920.

## Exact finite inputs

Extend the seventh-rung binary generator replay with the two changes at the end of this note. The additional dimensions are dim End_L(Q)=1, dim Z¹(L,Q)=15, dim Z¹(B,U)=4 and dim Hom_B(U,U*)=0. The seventh-rung replay already gives dim Z¹(L,W)=4 and the diagonal Hom table for End(W), W, W*. In particular H¹(L,W)=H¹(L,Q)=0. Here Q has no invariants: a fixed class would make the differences of a lift into a homomorphism L→⟨I⟩, impossible since L is perfect. The standard outer automorphisms of [L₄(2)](https://brauer.maths.qmul.ac.uk/Atlas/alt/A8/) and [L₃(2)](https://brauer.maths.qmul.ac.uk/Atlas/lin/L32/) act by inverse transpose (it is noninner because the natural and dual modules are inequivalent).

## Why J is complete

Its 2-core is its displayed module, which is characteristic; the simple factors of the quotient have different orders. No outer automorphism of either simple factor lifts: the part with nontrivial B-action is exactly W⊗U; dualizing either factor changes that module. Its module centralizer has no nonidentity unit: Q has only scalar endomorphisms, W⊗U has only scalar endomorphisms by the product action and the natural modules, and there is no mixing across the trivial/nontrivial B comparison. Its 1-cocycles are all inner. For Q this follows from the exact L check and perfection of B. For W⊗U, first restrict to L and subtract an inner cocycle (H¹(L,W)=0); the remaining values on B must be L-fixed and so vanish. Thus every automorphism is inner, and the group is centerless.

The abelianization of J is C₂, read by matrix trace on Q, since the simple quotient is perfect and the W⊗U module has zero coinvariants. The trace is the only invariant linear form on Q: pull back to End(W) and use its nondegenerate invariant trace pairing. Therefore S₀=K×J has abelianization C₂³.

## Rung eight and the remaining obstruction

For B₀ elementary abelian and S₀ centerless complete,
Aut(B₀×S₀)=(Hom(S₀,B₀)⋊GL(B₀))×S₀.
An automorphism preserves the center B₀ and induces an inner automorphism of S₀, leaving exactly a basis change and a central twist. Use dim B₀=3 and S₀,ab=C₂³ to get the stated G₈. Its moving factor is centerless, but not complete: changing the three multiplicity coordinates in F³ is an outer automorphism. Thus the first complete rung has not yet been reached.

For that moving factor, the invariant 2-core again gives the quotient B. Duality is excluded by the natural representation. The commuting module automorphisms are GL₃(F), and all allowed cocycles form Z¹(B,U)⊗F³. This gives the moving factor at rung nine. In its notation, the original B acts on C and the multiplicity B on U. The B-module C fits into 0→U→C→F→0 by the exact calculation: U injects as coboundaries and the remaining dimension is one. It has no invariant: if d is fixed by all conjugations, the differences are the coboundaries of d(b), so d(b) is fixed in U for every b, forcing d=0. Hence the extension is nonsplit.

## Why rung nine is complete

For the moving factor N=(C⊗U)⋊(B×B), the two quotient factors cannot swap: on restriction to the first, the module has trivial composition factors (from C/U), but on restriction to the second it does not. The outer automorphism of the first factor exchanges U with U* in the nontrivial composition factor of C. The outer automorphism of the second factor replaces its whole natural module by the dual. Neither can lift. The module centralizer has only scalar endomorphisms: End_B(C)=F since its restriction to U determines it (the difference would factor through the trivial quotient into C^B=0). Tensoring with the absolutely irreducible natural U leaves just scalars. Finally H¹(B×B,C⊗U)=0: restriction to the second factor yields a class in C⊗H¹(B,U), fixed under the first factor; this must vanish since C^B=0. After subtracting a coboundary the value on the first factor is fixed by the second and is therefore zero. As above N is centerless and all automorphisms are inner.

For completeness, the direct factors used in passing from rung eight to nine and in testing rung nine cannot mix. The groups K,J and the moving factor are centerless, directly indecomposable and pairwise nonisomorphic. For K any direct decomposition must place the indecomposable Heisenberg Sylow group in one factor, leaving the other in its center (or trivial). For a moving factor or J a direct factor with trivial image in the simple quotient factors would lie in the abelian 2-core and be central. In the two-simple-factor cases, separating the simple factors would make every mixed action (g−1)(h−1) zero on the 2-core; the recorded tensor product gives a nonzero mixed action. Finally, in a direct product of centerless indecomposable factors, the commuting projections onto a target factor have central, hence trivial, intersection; the target cannot split, so exactly one source factor projects onto it. Thus an automorphism can only permute isomorphic direct factors. Since the groups here differ in orders, no permutation occurs. Completeness of K,J,N proves completeness of G₉.

## Replaying the two extra linear checks

For Q in the seventh-rung program, delete the top-left matrix bit as a coordinate using the scalar identity relation. In act(a,ai,kind), apply conjugation to the basis matrices 2<<j for j=0,…,14, clear bit zero by XOR with Id when necessary, then shift right. Return those columns transposed to rows. Use dimension 15 for Q in cocycle and Hom. The resulting pair (cocycle("Q"),Hom("Q","Q")) is (15,1).

For B work inside the same 4×4 implementation by fixing the fourth coordinate. Replace g2 by 0x8142 (a cycle of the first three axes), keep the transvection g1, and use dimension three on the first three rows truncated to three bits. The dual action uses transpose(ai). This gives 168 matrices, cocycle dimension 4 and natural-to-dual Hom dimension 0.

# The diagonal principal-unit cover stabilizes at step three for p≥5

Continue the [first](littlewood-aut-principal-unit-cover-nonsplit-shear.md) and [second](littlewood-aut-principal-unit-cover-second-rung.md) ordinary successors with s=1 and n=k≥2. Put D=C_(p^k), U=Aut(D), L=Hol(D), P=S^D, T=Hol(C_p). For every p≥5 the original finite seed has first complete group at **exactly step three**:
```
G₂ ≅ (P⋊L) × T²,
G₃ ≅ (P⋊L) × (T wr C₂),
Aut(G₃) ≅ G₃ canonically via inn.
```
This eliminates the diagonal family as an unbounded-delay compiler even when the input size and p can vary.

## Proof

At the first successor, the compatible group is X=((D×A)⋊U)×B with A=B=C_p, on which t acts with weight t on D and t⁻¹ on A. The projection to L forgets A,B. From the second-step calculation the kernel at p≥5 is J=(A⋊F_p^×)×(Hom(U,B)⋊Aut(B)). The second factor is T, since k≥2 ensures Hom(U,B)=C_p. It commutes with the section L: its changes to section elements take values in B, which is central in X, and hence do not affect inner conjugation.

The section translations commute with the first factor of J (its automorphisms fix the D subgroup pointwise). Its multiplier t acts on A by t⁻¹ and on the scalar factor F_p^× trivially. Change the scalar coordinate from v to vt⁻¹. This is a multiplicative change of coordinates on U×F_p^× and makes the two weights independent. It gives J⋊L≅L×T×T, with only L acting on the simple factors. This proves the G₂ formula.

The base P is characteristic as the last nonzero derived group of every displayed full group. Its action centralizer in G₂ is T², and in the proposed G₃ is T wr C₂. Its coordinate permutation image is L. The normalizer of L in Sym(D) equals L because [L,L] is the regular D, and L itself is the normalizer of D. Remove the inner action of P⋊L from any automorphism. It now fixes P pointwise and induces identity on the quotient P⋊L. On the direct factor H centralizing P it restricts to an arbitrary automorphism of H. A remaining displacement of a P⋊L element into H would have to lie in Z(H), since the two original factors commute. Here H is centerless, so no displacement remains. Consequently an ordinary Aut step takes just H to Aut(H).

For H=T², put V=C_p² and C=(F_p^×)² acting by diagonal matrices. V is the characteristic full normal p-core. Automorphisms are V⋊N_GL₂(F_p)(C): a compatible linear action on V determines the induced map on C by faithfulness, and the residual cocycle into V is an inner translation by the fixed-point-free central element −I. The normalizer of C is the monomial group C⋊C₂, using its two common eigenspaces. Thus Aut(T²)=T wr C₂. For H=T wr C₂ apply the same argument with C⋊C₂ in place of C; V remains the normal p-core and −I remains central in the complement. Here C is characteristic in the complement. Any abelian subgroup containing a swapping element intersects C in at most the scalars and so has size at most 2(p−1), strictly below |C|=(p−1)² for p≥5. Thus every normalizing matrix normalizes C and is already monomial. This proves completeness of T wr C₂ and hence of G₃. G₂ doubles on taking Aut. G and G₁ both have nontrivial center (B is central at G₁), so neither is a previous complete stage.

## The ternary branch

At p=3 the weight t=t⁻¹ mod 3 permits the extra F=Hom_U(D,A). Its second group still has trivial center when n=k. Indeed in J⋊L a central element must lie in J, since L is centerless. Commuting with all inner lifts of section elements means the corresponding automorphism of X displaces them only by central elements of X, i.e. elements of B. This forces its two first-factor shift coordinates (A,F) to vanish. Commuting with the A shifts forces its scalar v to be 1. The other J factor is T=S₃ with trivial center. Thus G₂ is centerless and [Wielandt's theorem, in Thomas's monograph](https://sites.math.rutgers.edu/~sthomas/tower.pdf#page=37), guarantees eventual finite stabilization. The fixed depth-three formula is not asserted at three: both the mixed shear and the monomial normalizer argument change. No result here gives a reset or decides arbitrary finite seeds.
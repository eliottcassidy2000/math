# Two A5 tensor legs share one field twist, and the ordinary tower stops

Extend [Gauss's symmetric-leg completion criterion](https://github.com/eliottcassidy2000/abstract-structures/commit/f78865d2c7ccaac290c50a9baf9abdef818de290) to a non-prime-field register. [Feng's distinction between independent wires and a common label](https://arxiv.org/pdf/2612.21913v1) has a concrete symmetry counterpart: two locally valid field twists cannot be chosen independently after tensoring over a common field.

## Normalizer criterion

Let N be a product of nonabelian simple groups acting faithfully on a finite, irreducible F_p module V. Assume H¹(N,V)=0. Put H=N_GL(V)(N). Then
```
Aut(V ⋊ N) = V ⋊ H,   and V ⋊ H is complete.
```
The centralizer of N in GL(V) is the multiplicative group of a finite field, by Schur and the little Wedderburn theorem. Thus it is abelian and prime to p. The subgroup N is characteristic in H: its simple factors group into H-orbits, whose subproducts are precisely the nonabelian minimal normal subgroups of H. Indeed a distinct minimal normal subgroup disjoint from N must centralize N, and the centralizer is abelian. Also O_p(H)=1: a normal p-subgroup has trivial intersection with N, centralizes it, and must vanish. Therefore V is the characteristic p-core in both semidirect products.

In either product, every automorphism restricts to a linear map g on V that normalizes the represented quotient, since the action is faithful. The residual complement changes are exactly 1-cocycles. For H they are all coboundaries: first subtract a coboundary to make the restriction to N vanish, then the remaining values are fixed by N and hence zero. The normalizer of H in GL(V) is H itself because N is characteristic in H and H was defined as the full normalizer of N. These observations identify both ordinary automorphism groups, and both original centers are trivial (faithful quotient and no fixed vectors).

## Exact example: A5 × A5

Let L=SL₂(F₄)≅A₅, W its natural two-space, N=L×L, and V=W⊗_(F₄)W viewed as an eight-dimensional F₂ vector space. Then
```
H = (F₄^× × L²) ⋊ (C₂ × C₂).
```
The last two involutions are common squaring of the field coordinates and swap of the two legs. The field involution inverts the scalar group; the leg swap fixes it. Each leg by itself has the outer squaring automorphism. **Only the common simultaneous twist lifts on V**; twisting just one leg does not. Consequently the ordinary tower here goes from order 921,600 to the complete group of order 11,059,200.

To verify the claims, the two F₄ constituents of F₄⊗_(F₂)V are W⊗W and W^(2)⊗W^(2). They are irreducible and inequivalent: the natural module is absolutely irreducible (the upper and lower elementary unipotents have different fixed lines), and its square twist changes the trace of the determinant-one matrix with rows (0,1),(1,ω), where ω²+ω+1=0. Thus Frobenius transits the two distinct constituents, proving F₂ irreducibility. Faithfulness follows because a pair acting trivially on the tensor must have scalar factors and L has trivial center. The commutant over F₂ is F₄: the scalar ring F₄ is contained in it, and after extension to F₄ the two nonisomorphic absolutely irreducible constituents bound its dimension over F₂ by two.

Aut(L)=S₅, whose sole outer class is represented by entrywise squaring, as shown by the same trace change. A quotient automorphism may permute the legs and choose inner/outer maps on both. A single outer choice changes the two constituents to W^(2)⊗W and W⊗W^(2), an entirely different unordered pair. Both outer choices together swap the old constituents and are realized by the actual field involution. The kernel over the quotient consists of F₄ scalars. This proves the displayed H, including its splitting.

Finally H¹(N,V)=0 can be checked after extension to F₄, since the cocycle equations and coboundary image are linear and scalar extension preserves their exactness. For either external tensor constituent, restrict a cocycle to one simple factor: its class is H¹(L,W) tensored with the other factor's module, with no invariant class under the other factor. Subtracting a coboundary then leaves values fixed by the first factor, again zero. No assertion about H¹ of a single natural A5 leg is needed.

This is a literal common-field restriction, not an analogy based only on coinciding group orders. It complements the [ternary tower whose last asymmetry comes from a nonsplit module](https://github.com/eliottcassidy2000/math/commit/eb981b9141970fc53cbf8843e60b940dee578971).

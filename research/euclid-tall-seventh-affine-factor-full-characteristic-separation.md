# The tall seventh affine factor splits in the whole ordinary tower

For p≥5,e=3,T=4 use the [exact sixth group](./automorphism-tower-shortest-tall-carry-outer-agl3.md)
```
G₆ = J × AGL₂(Z/p²) × Q.
```
[Euler's reducer](https://github.com/eliottcassidy2000/math/blob/41eaf6b11b44424b983ba49e8a778eaa6aa9f1a7/research/euler-tall-seventh-affine-factor-conditional-reducer.md) gives Aut(Q)=AGL₃(F_p)×Aut(R)_χ, but requires isolating Q in the full sixth group. We prove that isolation by showing that **Q is directly indecomposable**. Thus the full seventh group is
```
G₇ = J × AGL₂(Z/p²) × AGL₃(F_p) × Aut(R)_χ.
```
Combine the calculation below with Hardy’s compatible residual computation to prove that G₇ is the first complete rung.

## The interaction which prevents a direct decomposition of Q

Use the notation of the sixth-rung computation: inside D=Aut(B) there is the abelian normal module N=S⊕M with S=sl₃(k) and M=W⊗k³, W=k³ the natural AGL₂ module (using its homogeneous coordinates). The action on N/S is the lower affine action on W times the upper multiplicity action GL₃(k) on k³; the extra transfer rows vanish modulo S. There are independent surjections
```
π_low: Q → AGL₂(k),    π_up: Q → GL₃(k).
```
Their joint kernel is solvable, directly from the sixth group presentation: it is built from the additive banks, the scalar k×, the congruence module, and the additive transfer rows. The quotient by the solvable radical is therefore PSL₂(k)×PSL₃(k) (the kernels of the corresponding projective maps of the two target groups are solvable).

A solvable direct factor of Q would centralize the perfect residual Q^(∞), hence lie in X by [Euler's centralizer computation](./euler-tall-sixth-perfect-residual-centralizer.md). It would then be abelian, and an abelian direct factor of the centerless Q is trivial.

Suppose instead that Q decomposes into two nonsolvable direct factors U,V. Their images in PSL₂×PSL₃ are commuting normal subgroups covering the product, so after swapping names U has the lower simple image and V the upper one. The action of V on N/S has no nonzero fixed vector. To see this, take commutators of V with lifts of pure upper SL₃ elements (lifts with trivial lower coordinate). By normality these commutators lie in V and have trivial lower coordinate. Their upper images generate SL₃: they project onto PSL₃ by perfection, lie in SL₃ by determinant, and a subgroup of SL₃ surjecting onto PSL₃ is the whole SL₃ since SL₃ is perfect and the residual quotient would be a quotient of its center. Their action on N/S is therefore the genuine natural upper action on the multiplicity factor, with zero fixed space.

On the other hand [U,N]S/S is nonzero. Use commutators of U with lifts of pure lower SL₂ elements; they have trivial upper coordinate and have nontrivial lower projective image, hence act nontrivially on W and on N/S. Since U is normal, [U,N] lies in U. Thus V must fix its nonzero image in N/S because U and V commute, a contradiction. This argument uses the mixed tensor module, not just the list of simple composition factors.

## Apply characteristic decomposition

The three factors in G₆ are centerless directly indecomposable and pairwise nonisomorphic. J has the original large PSL composition type. AGL₂(Z/p²) has only PSL₂(k) of nonabelian simple type, while Q has both PSL₂(k) and PSL₃(k). By uniqueness of finite direct decomposition together with centerlessness, no automorphism can mix these factors: there are no homomorphism twists into their trivial centers. Hence Aut of the product is the product of their automorphism groups. The two old companions are complete, and Euler's reducer now applies exactly in the whole group.

## Completion, with an independent seventh-factor shortcut

[Hardy's compatible residual calculation](https://github.com/eliottcassidy2000/math/blob/21d1a77774443c354e5d104d36eafcb9e0107de9/research/hardy-shortest-tall-rotation-first-complete-rung-seven.md) shows Aut(R)_χ≅R and in fact that R itself is complete. The same mixed-module argument above shows **R is directly indecomposable**, which gives another short proof of seventh-factor separation:

* Q=X⋊R with scalar character χ on X. Because χ is nontrivial, Q'=X×R': commutators with R generate X, and R' acts trivially on X. Thus Q^(∞)=R^(∞). The equality C_Q(Q^(∞))=X then gives C_R(R^(∞))=1. In particular a solvable direct factor of R is impossible.
* Removing X does not change the lower and upper affine/linear projections or their actions on N/S=M. The same contradiction between their two putative commuting normal direct factors therefore applies to R. Both simple types are still present, so R is directly indecomposable and cannot be isomorphic to either AGL₂(Z/p²) or the new AGL₃(k), which have only one of its two simple types.
* J's simple type is different, and the three other companions are complete and pairwise nonisomorphic. All four factors therefore stay isolated at the seventh step. Its completeness follows, and the explicit outer basis changes on rung six make seven the first complete rung.

This separates factors by their mixed action, rather than comparing potentially coincident orders of large groups.

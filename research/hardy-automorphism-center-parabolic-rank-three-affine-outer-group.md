# At center rank three the abstract outer group becomes affine

[Shannon's center-parabolic theorem](https://github.com/eliottcassidy2000/math/blob/90060e711cdd442478e1819538b941c17a2b790e/research/shannon-automorphism-tower-actual-quotient-h1-zero-and-parabolic-outer-action.md) shows that every automorphism of P=Hom(T,W)⋊GL(T) is geometric when dim T≥4 over F₂. The sharp rank-three replacement is
[
 \operatorname{Out}(P)\cong W\rtimes \operatorname{GL}(W)=\operatorname{AGL}(W)
 \quad (\dim T=3,\ \dim W\ge1).
]
The geometric subgroup has index 2^(dim W) in Aut(P). For dim W=2 this changes the six-element geometric outer group to S₄ of order 24. This is an abstract small-rank model; the actual repeated-rank state has dim T=5.

## Proof

Put R=Hom(T,W) and G=GL(T). The characteristic radical R=O₂(P), the induced inner action on G, and the induced GL(W) multiplicity action on R follow by exactly Shannon's argument, which requires only rank three for these steps. Explicitly R is a sum of identical simple dual-natural modules; an abstract quotient automorphism preserving their isomorphism type must be inner by faithfulness of the dual representation. After composing with a quotient lift and a geometric GL(W) action, an automorphism is identity on R and G, hence has the form (r,g)↦(r+b(g),g) for a crossed map b:G→R. Inner maps of this normalized form are precisely crossed maps given by a coboundary, since an inner map inducing the identity on centerless G must come from R. The geometric GL(W) action splits this quotient and acts on b on its W factor. By [Euclid's rank-three calculation](https://github.com/eliottcassidy2000/math/blob/01019df43213f7eafd0eb69a0cbe803a8ec1ecfa/research/euclid-automorphism-quotient-obstruction-rank-three-classification.md) H¹(G,T*) is one-dimensional, so H¹(G,R)=W with its ordinary GL(W) action. This gives the asserted affine outer group. An independent column-matrix Cayley replay gives 168 states, 1,008 directed generator edges and rank 14 on 18 binary variables; inverse transpose transfers the calculation from the natural to the dual module.

The geometric image contains all inner automorphisms and induces just the linear complement GL(W). Indeed the setwise-W normalizer consists of arbitrary W-block, T-block and shear; the T-block and shear already act by inner automorphisms. The multiplication above shows that the extra rank-three translations are not realizable on W⊕T.

## Why this need not create a center-valued residual cocycle

Even when dim W=1, the actual coefficient module Z=W⊕T still has H¹(P,Z)=0 for dim T≥3, a different invariant from H¹(G,R). For a cocycle f:P→Z, project f|R to T. This is a linear G-map R→T, so vanishes by non-self-duality of T. Consequently F=f|R is an additive W-valued map. Let f_T(A) be the T-component on A∈G. Conjugating r∈R by A gives
[
 F(r A^{-1})=F(r)+(r A^{-1})f_T(A).
]
Take any nonzero w∈W and a linear ℓ with ℓ(w)=1. Define h∈T by ℓF(w⊗φ)=φ(h) for all φ∈T*. Substitution gives f_T(A)=h+Ah. Subtract the coboundary from h. Now f|G is W-valued, hence zero since G is perfect, and F is a G-map to W, hence zero. This direct contraction uses one row rather than two and applies in particular at dim W=1. The appearance of abstract outer translations at dim T=3 therefore does not itself create a new residual class for Z. The old independent natural factor's rank-three obstruction remains distinct.

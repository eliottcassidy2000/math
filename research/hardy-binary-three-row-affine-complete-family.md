# The terminal ternary-tournament factor is one member of a uniform complete family

The [ninth-rung proof](https://github.com/eliottcassidy2000/math/blob/33b9e7feecf8e8713b87d517fff2b6caebfe6946/research/hardy-ternary-wreath-first-complete-rung-nine.md) uses a three-by-three binary matrix bank. The dimension of the input leg is not essential. [Gauss handles m≥3](https://github.com/eliottcassidy2000/abstract-structures/blob/225db232baae4a4073513dc8aed969d300b6dd52/concepts/marked-path-jet-comparison/cocycle-asymmetry-completes-matrix-register.md) and [Weil handles m=2](https://github.com/eliottcassidy2000/abstract-structures/blob/2d13a37d2a514d7921380a628cde00c13e574b0c/abstract-concepts/nonsplit-module-stops-ordinary-automorphism-tower.md) independently; the argument below includes the one-column case where the second-factor argument is unavailable.

Let G=GL₃(F₂), U=F₂³ natural, W=F₂^m and
```
B_m=(U⊗W)⋊G,
```
where only G acts on the first leg. For **every m≥1**, B_m is centerless but not complete, and its first ordinary automorphism group is complete, of order
```
2^(4m) · 168 · |GL_m(F₂)|.
```
This is a family of abstract groups; only the m=3 instance is the unfinished factor of the particular ordinary tournament tower.

## The same nonsplit block on each input coordinate

Put X=Z¹(G,U), of dimension 4 by the six-variable replay in the linked proof. Its principal submodule is U and X/U is a trivial line. The natural action on cocycles gives
```
(g·f)(h) = f(h) + (h−1)f(g).
```
So X has no fixed vector and the extension is nonsplit. Its unique simple submodule is U, and End_G(X)=F₂: distinct scalars on the submodule and quotient would split the extension, and Hom_G(F₂,U)=0. As before O₂(B_m)=U⊗W, and the graph outer class of G cannot lift because U and its dual are inequivalent. Thus
```
Aut(B_m)=(X⊗W)⋊(G×GL(W)).
```
Its ratio in order to B_m is 2^m|GL(W)|>1, which exhibits a strict first step from the centerless group.

## Completeness, including the exceptional one-coordinate case

For m≥2 the two quotient factors cannot interchange. Their orders differ except at m=3; at m=3 their action has different coinvariants, three dimensions for G on X⊗W and zero for GL(W). These factors are characteristic also at m=2, where GL(W)=S₃ is the solvable radical of the quotient. Neither side admits a non-inner action compatible with the module. On the first, the inverse-transpose class would replace the unique nontrivial simple type U by U*. On the second, there are no outer automorphisms for m=2, and the inverse-transpose class for m≥3 would replace the natural module W by its inequivalent dual. These are the usual automorphisms of binary general linear groups. The only equivariant automorphism on X⊗W is scalar, hence identity over F₂.

For a cocycle on G×GL(W), restrict to GL(W). Its cohomology class lies in X⊗H¹(GL(W),W) and is fixed by the first factor, by applying the cocycle identity to commuting group elements. But X^G=0, so that class is zero. Subtract a principal cocycle. The remaining values lie in the GL(W)-fixed space of X⊗W, which is zero for m≥2. Thus the entire cocycle is principal.

For m=1 that last fixed-space argument is unavailable, but H¹(G,X)=0 directly. A cocycle valued in X projects to a homomorphism G→F₂, hence projects to zero since G is perfect. It takes values in the principal submodule U. Choose the convention u↦[h↦(h−1)u] for its inclusion in X. Under this convention the action formula above says that the coboundary in X of any x∈X is exactly the U-valued cocycle represented by x. In other words every U-valued cocycle becomes principal in X. This fills the one-coordinate seam without silently applying a two-factor argument at m=1. The only allowed action on G is still inner, and End_G(X)=F₂.

In every case the quotient is centerless and the module has no fixed vector. Therefore Aut(B_m) is complete. The m=1 terminal group has order 2,688; m=2 gives 258,048; m=3 gives 115,605,504. The group-law mark is the difference from a symmetric tensor product: the nonsplit four-dimensional block defeats the obvious leg exchange when the two acting groups happen to have equal order.

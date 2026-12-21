# The reverse-shear test reduces exactly to a split binary module calculation

Continue the [two-character cutoff](./automorphism-tower-reverse-translation-cocycles-two-character-cutoff.md) in its fresh-rank state. Set A=Aut(H), Z=Z(H)=W⊕T with dim W=2, A₀=ker(A→GL(Z)), and let P be the full center-action group
```
P = { (w,t) ↦ (w+b(t), Gt) : b∈Hom(T,W), G∈GL(T) }.
```
The map A→P splits. Consequently **every** P-equivariant map from A₀/(A₀′ A₀²) to Z occurs as the restriction of a reverse-translation cocycle. This reduces the outstanding two-character test to extending a map of explicit finite P-modules; there is no additional group-cohomology obstruction at this layer.

## A section using only the trivial multiplicity coordinates

Use the [folded normal form and full center action](./automorphism-tower-twisted-core-rigidity-and-next-center-growth.md). In its middle group X×(D⋊Y), where D=<u>⊕T⊕V, the T coordinates form a central direct factor: the retained bank acts trivially there and does not have any displacement into T. The group morphisms used for the section fix X, Y, u, and V; send t∈T to Gt+b(t) where the two components of b take values along u and the central X element z. These maps are middle-group automorphisms since they act invertibly on T and add central displacements. They preserve all marks and the normalization compatibility by fixing the image of j₁ and taking the identity coordinate map on its S⊕H summands. In the outer G functor their action on its tensor coordinates is induced by their action on the marked middle module, as in the exhaustion formula. Thus these lifts are multiplicative: the composition on the only moving coordinates T is exactly the displayed composition in P, the same maps fix u,z pointwise, and the induced tensor action composes as well. Their center action is precisely the prescribed element of P, so they give a section without further choices of crossed maps.

## Exact character test

Let E=A₀/(A₀′ A₀²), with P acting by conjugation via the section. A crossed map d:A→Z restricts to an ordinary homomorphism on A₀, since A₀ acts trivially on Z. The crossed identity implies that its restriction is P-equivariant. Conversely, for any f∈Hom_P(E,Z) define
```
d(a₀ s(p)) = f([a₀]),   a₀∈A₀, p∈P.
```
In the product a₀ s(p) b₀ s(q), the A₀ component is a₀(s(p)b₀s(p)^(-1)). Equivariance gives exactly the crossed identity. Adding a cocycle inflated from P does not affect this restriction.

Let S=Z⊗C⊂A₀ be the displacement group for invariant character space C, and write i:S→E for its natural P-equivariant map. For any f the composition f i is scalar in each Z coordinate because End_P(Z)=F₂. Thus the full space of reverse-shear functionals from the cutoff note is precisely the image of
```
Hom_P(E,Z) → Hom_P(Z⊗C,Z)=C*,    f ↦ f i.
```
In particular, nonzero survival of one of the two candidate directions is a question about equivariant extension, not simply whether its image in E is nonzero. Equivalently one can compute this image by linear equations in a presentation of the binary abelianization of A₀ and the named GL(T) and T→W generators. The full code stabilizer and the actual rank of this restriction image are not computed here.

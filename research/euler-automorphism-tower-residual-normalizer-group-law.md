# The residual marked normalizer is an affine group times two bits

The [ambient marked normalizer calculation](./automorphism-tower-marked-action-normalizer-exact-residual-group.md) gives the index of the actual marked action. Its residual group, not just its order, is
```
N_GL(C)(ρ(M₁))/ρ(M₁) ≅ C₂² × AGL_m(2).
```
Here the affine group acts on the **dual** bank V*, and the two C₂ directions are the shear of u by z and the shift of the X lift by u modulo z. This is an ambient statement; it does not assert that the quotient from actual compatible middle automorphisms is all of this group.

Indeed use the explicit blocks in the ambient calculation. Modulo ρ(M₁), take representatives fixing T pointwise and of the form
```
z ↦ z,  u ↦ u+a z,
x_lift ↦ x_lift+b u,
v ↦ Jv+ell(v) x_lift,
```
where J∈GL(V), ell∈V*, a,b∈F₂. They are unique as cosets: the discarded T basis change, T→W and V→Z maps, and x_lift→x_lift+z are exactly the actual action in these coordinates. The old GL(Uold) contributes no quotient. Composing two representatives in the order unprimed after primed gives
```
(a,b,J,ell)(a',b',J',ell')
  = (a+a', b+b', JJ', ell∘J'+ell').
```
The extra terms ab'z in the X lift and b ell'(v) u in the V block belong to the discarded actual action. Consequently each of the two bit coordinates is independently a character, and the bank part is the usual affine group (change coordinates to ell∘J⁻¹ to write the translation part with a left action); the dual or opposite convention gives the same abstract group.

The low-rank residual groups are C₂³ at m=1, C₂²×S₄ at m=2 (the affine action on its four points is faithful and has order 24), and C₂²×AGL₃(2) at m=3. Thus the order 96 case is not a cyclic 96-clock or a product with all bank parameters commuting. The group law retains exactly who can permute the affine bank addresses. The discarded cross terms also show why this quotient decomposition is not an assertion of a commuting section for the ambient projection. The [displacement relation test](./euler-automorphism-tower-repeated-rank-quotient-coboundary-vanishes.md) is still required to determine the subgroup realized by actual lifts.

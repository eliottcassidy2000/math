# The bulk decrement regenerates a full elementary shear bank

Combine the [bulk decrement](./euler-automorphism-tower-many-character-decrement.md) with the [single-bit triangular successor](./automorphism-tower-decrement-outer-bit-regenerates-triangular-control-register.md). With m distinct rigid dual-affine factors the next marked outer group is exactly C₂^m, and its action on the m+1 character directions is faithful. It is not m independent two-dimensional blocks: all m shears share one line.

Use the same normalization hypotheses as in the single-bit result, with H/[Y,H] now of dimension m. Write V=F₂^m and let ell:H→V be the quotient map, in the order of the named input factors. Put T₀=F₂ p⊕V* (the m new outer directions). On a coordinate c=i t+s f+h, (x,ν) in T₀ acts by adding (x i+ν(ell(h)))f. The old geometric mark is U⊗f as in the one-bit note. In the middle group T₀×Y any cross map Y→T₀ preserving the image H of j vanishes on H, and Y/H is perfect. The automorphism on Y preserving H is inner by the product proof, so fixes ell pointwise.

The allowable normalized coordinate changes are
```
d(f)=f,  d(t)=t+ε f,
d(h)=τ(h)+α(ell(h))t+β(ell(h))f,
```
with τ inner, α,β∈V*. Indeed these are exactly the invariant off-diagonal functionals, and compatibility with j determines the H component. On the coordinates (i,ell(h)) the induced map is (i,v)↦(i+α(v),v). The T₀ pairing above is nondegenerate on these coordinates, so compatibility forces the contragredient action (x,ν)↦(x,ν+xα), and this action suffices. These maps preserve the defining relations and square to identity when ε=β=0 and τ=id. The ε and β changes are inner from T₀; the τ changes are inner from Y; the preliminary normalizations are inner as in the single-bit case. This proves that the outer space is precisely the m independent α parameters, not GL_m mixing.

Let E be the character register T₀* plus the extra trivial X-sector line from the one-bit calculation. Its dimension is m+2. Write a character of T₀ as (u,v)∈F₂⊕V. Then α acts by (u,v)↦(u+α(v),v). For m≥1 the fixed subspace of E has dimension two; the span of all displacement images has dimension one. The common fixed plane includes the extra X line, while the displacement line is inside the character sector. Every nonzero α moves exactly one bit (rank one), but forgetting the m named α's loses the entire V input of the perfect evaluation pairing α(v). In particular the m-bit bank is not equivalent to a single transvection padded with trivial summands: such a padding has a larger fixed space for m>1.

Inserting the marked semidirect description into the tensor-valued step uses the same conditions as in the one-bit calculation: the R action is trivial on E and the inner maps land in the complement. The translation module B^4⊕(B⊗E) then has, for the retained outer bank alone, fixed dimension 6 dim B and total dimension (m+6) dim B; the common span of displacements is exactly one copy of B. These are fixed spaces for the named outer bank, **not** the center of the whole next group. The full automorphism exhaustion for this twisted translation module is not proved here, so neither recurrence nor a halting reduction follows.

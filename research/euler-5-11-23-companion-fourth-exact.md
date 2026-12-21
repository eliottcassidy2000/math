# Exact fourth ordinary rung of the 5–11–23 companion control

Use the [third receipt group and its normalizer](euler-5-11-23-receipt-linear-normalizer.md). Write it G₃=V⋊D, V=F₂⁵⊗F₂⁶ and
```
D=GL₅(2) × AGL₂(5) × AGL₂(11) × AGL₂(23) × AGL₁(5) × (AGL₁(11) wr C₂).
```
Only GL₅ and the wreath swap act on V. Let C=C_GL₆(2)(s), where s swaps the two wreath coordinates. Then the full ordinary fourth group is
```
G₄ = V ⋊ (D × C),
```
with the old D action and independent right C action. In particular Out(G₃)≅C, not just a lower bound.

**The wreath factor is complete.** Write it as F₁₁²⋊M with M the group of invertible monomial two-by-two matrices. Its translations are the characteristic largest normal 11-subgroup because M has order prime to 11. Any automorphism acts there through a linear normalizer of M and its remaining cocycle is inner by the central scalar −I. The derived group of M is the reciprocal diagonal C₁₀. Its order-five subgroup has two distinct eigenlines, so any normalizer of M permutes these lines and is itself monomial. This proves completeness. It also proves direct indecomposability: the translation group is irreducible under M and every nontrivial normal subgroup meets it nontrivially, by faithful action. The single affine factors have the analogous properties, with full GL or scalar action. The factors of D are pairwise nonisomorphic (distinct orders), centerless, directly indecomposable, and all except the GL₅(2) leg are complete. The possible outer action on that leg is excluded below by compatibility.

**Translations and quotient.** Every affine or wreath factor in D has trivial 2-core: a normal 2-subgroup must centralize its characteristic odd translation group, whose centralizer equals those translations. GL₅(2) also has trivial 2-core. Hence V=O₂(G₃) is characteristic. Quotient automorphisms preserve the listed distinct direct factors of D. On the GL₅ leg, compatibility with V forces an inner automorphism: a compatible linear map preserves the full left matrix algebra spanned by GL₅, and on that algebra all coordinate changes are conjugations by GL₅. On every other leg, completeness already gives inner. Thus after an inner adjustment by D the induced quotient map is identity.

**Cocycles and residual change.** Every cocycle D→V is principal. On GL₅ this holds on each copy of the natural module: for a transvection I+E_ij, its square kills the j-coordinate of the value, commuting disjoint transvections kills every non-i coordinate, and the relation [t_ij,t_jk]=t_ik makes the remaining entry depend only on its column. These values are the coboundary of the vector of those column values. Subtract that coboundary, so the cocycle vanishes on GL₅. Since other factors commute with GL₅, their cocycle values lie in its zero fixed space. After an inner translation adjustment, the automorphism now fixes D pointwise, leaving exactly C on the right receipt axis, as in the preceding normalizer computation. Every right C map occurs. The inner copy of G₃ intersects this complement trivially because a conjugation fixing D pointwise projects to its trivial center, and its remaining translation is fixed by GL₅ only when zero. This proves the split formula.

The fifth-step and first-complete tests for this control still require the characteristic structure of G₄, whose right group C already has a nontrivial normal 2-subgroup. This is not the full rotating 5–11 timer or the shortest tall rotation.

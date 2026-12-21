# A sharp depth threshold for mixed determinant corrections

Combine [variable-depth affine groups](euler-multiheight-affine-variable-reading-depth.md) and [central corrections at depth one](gauss-multi-height-central-automorphisms-no-mixed-carry.md). Let Q_u=(E[p^u])^r⋊Aut(E), with maximum height A, gaps d_i and suffix counts M_i. Write L=A−u, l_i=d_i−1, t_i=min(L,l_i), and v_i=v_p(M_i). The abelianization p-shore has cyclic lengths l_i, the center is cyclic of length L, and the center inclusion in compatible principal-unit coordinates is multiplication by p^(u−1)M_i into each gap.

A central correction f:Q_ab→Z(Q) has coordinates f_i mod p^t_i (images of source generators are p^(L−t_i)f_i). Therefore
```
λ(f) = Σ p^(u−1+L−t_i) M_i f_i  (mod p^L),
(f ⋆ g)_j = f_j+g_j+λ(f)g_j  (mod p^t_j).
```
Here λ(f) represents f composed with center inclusion. If k≥2 heights, all its terms have valuation at least one: u−1+L−t_i=A−1−t_i≥A−d_i≥1. Thus every f lifts to an automorphism. More importantly **all mixed gap terms vanish at every translation depth**, not only at u=1:
```
u−1+L−t_i−t_j ≥ A−1−l_i−l_j = (k−1)+Σ_(h≠i,j) l_h ≥ 1.
```
Accordingly the central-automorphism group is exactly ∏ C_(p^t_i), by the same cyclic principal-unit chart separately in each gap. Its exponent bounds the next ordinary center: any central element of Aut Q_u commutes with Inn Q_u, so has this form. For k=1 and u=1 the earlier tame exceptional case remains; for k=1 and u≥2 all corrections lift too and give the single cyclic C_(p^t_1).

This provides a precise negative design criterion. Thickening the translation bank can alter which central scalar digits are visible in abelianization, but cannot introduce a mixed return between distinct gap characters in the central automorphism group. Any proposed instruction that needs a genuine mixed return must act outside these central corrections (for instance through an opposing shear bracket). This does not compute the full invariant subgroup of central automorphisms under ordinary Aut.

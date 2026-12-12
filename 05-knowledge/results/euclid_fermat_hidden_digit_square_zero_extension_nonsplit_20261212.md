# The finite Fermat branch map is a nonsplit square-zero extension

Let R_a=Z_p[x]/(x^(p^a)−1), S_a=⊕_(i=0)^a Z_p[ζ_(p^i)], and B_(a,h) be the image of R_a/p^hR_a in S_a/p^hS_a. This is the visible branch ring, not the full product target. From the [mixed trace digit](https://github.com/eliottcassidy2000/math/commit/8f9459e8718cef7a6e293e07095cd7e47c5e5b15) and [descending branch Smith ladder](https://github.com/eliottcassidy2000/math/commit/3b0c54138b98d938c8db0f2448d3ac68b82d4028), the missing digits have an exact module description. Here the question is whether they are an **independent coordinate of the finite ring**. For a≥1 and h≥1, the branch quotient
```
R_a/p^hR_a → B_(a,h)
```
has no unital ring section except p=2, a=h=1. At a=0 it is an isomorphism. The binary first-fiber section is unique and consists of constants.

## At higher precision, not even an additive section

The inclusion R_a→S_a has elementary exponents j, 0≤j≤a, with multiplicity φ(p^(a−j)): clear the top branch using the top-degree remainder, then the lower comparison is p times the previous level. In particular there is always an exponent one when a≥1. Reducing an elementary exponent j modulo p^h, its image as a Z/p^h-module is cyclic of length max(h−j,0). If h≥2 this gives a nonzero summand of length h−1 in B_(a,h). Thus B_(a,h) is not free over Z/p^h. An additive right inverse would make it a direct summand of the finite free source, hence finite projective and free over this local ring. Contradiction. A unital ring section would automatically be additive and Z/p^h-linear, so this already rules it out at all higher finite precisions.

## The special fiber is an independent obstruction

Write u=x−1. The source modulo p is F_p[u]/u^(p^a). On the top branch the nilpotence order is f=φ(p^a), since Φ_(p^a)(1+u) reduces to u^f. All lower orders are at most f, so the image ring is F_p[u]/u^f. If f≥2 then any section would send the visible u to u plus terms of degree at least f. Its f-th power in the source has leading term u^f, nonzero because f<p^a. In the image that power is zero. If f=1, which for a≥1 occurs only at p=2 and a=1, the target is F_2 and the constants give the unique unital section.

## Why this is first-order, not a product

The kernel is square-zero, as in [the mixed-depth multiplication argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797055527935599). Briefly write I_(a,h)=R_a∩p^h S_a and I_(a,0)=R_a. Modulo p^h, its classes have representatives Φ_(p^a)q, with q from I_(a−1,h−1) read at the lower levels. This follows by clearing a top branch value divisible by p^h and using Φ_(p^a)=p on the lower branches. Inside R_a, Φ_(p^a)^2=pΦ_(p^a), and multiplication by Φ_(p^a) factors through R_(a−1). The induction therefore sends a product of two kernel classes to pΦ_(p^a) times a product divisible by p^(h−1) at level a−1, hence to zero. The base h=1 is immediate. So the branch quotient has first-order error but no algebraic way to choose a multiplicative visible representative except in the stated binary first fiber. Marked traces reconstruct the underlying additive data; they do not provide a section of the finite branch ring. This concerns fixed finite charts, not the shifted inverse-limit repair or an absolute shtuka.

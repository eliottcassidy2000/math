# Successive upper-center layers have an additive shear quotient

For an abelian marked module H with action of A, write T=H⋊A, let ℐ be the image of the augmentation ideal in End(H), and use the [two-flag spaces](https://github.com/eliottcassidy2000/math/blob/99f0a6bcc5588a57293044c4dc25627a76a02ced/research/automorphism-loop-nonscalar-shear-two-sided-flag.md)
```
F_j={X: I^s X I^(j−1−s)H=0 for every 0≤s≤j−1}.
```
Set F_0=0, E_j=ℐ∩F_j, H_j={h:I^j h=0}, and C_j=Z_j(A)∩{a:ρ(a)−1∈F_j}. Then the upper-center layer splits as
```
Z_j(T)/Z_(j−1)(T) ≅ (H_j/H_(j−1)) × (C_j/C_(j−1)).
```
There is a certified additive read of the new complement degree:
```
C_j/C_(j−1)  ↪  (Z_j(A)/Z_(j−1)(A)) × (E_j/E_(j−1), +),
 a ↦ (a mod Z_(j−1)(A),  ρ(a)−1 mod E_(j−1)).
```
The injection describes exactly which old central layer and new matrix digit jointly suffice. Its image need not be the entire product.

## Why a multiplicative quotient becomes additive on this grade

[Euler's action-ring quotient](https://github.com/eliottcassidy2000/math/blob/a2019ed811ff06ab775557df91f265b811eb17fd/research/euler-twisted-kernel-two-flag-ideal-test.md) records membership by reduction modulo a two-sided ideal. For the *successive* grade one has the stronger one-step multiplication rule
```
ℐF_j + F_jℐ ⊆ F_(j−1).
```
Indeed one augmentation factor on either side of X supplies the exact missing factor in the defining two-sided word of length j−1. In particular E_j·E_j⊆E_(j−1). For a,b∈C_j the difference
```
ρ(ab)−1 − (ρ(a)−1) − (ρ(b)−1) = (ρ(a)−1)(ρ(b)−1)
```
therefore disappears in E_j/E_(j−1). This makes the displayed read a homomorphism to an additive group. Its two coordinates vanish precisely when a lies in C_(j−1), which proves injectivity. Also (ρ(a)−1)H⊆H_(j−1) by the r=0 flag test, so the action of C_j on H_j/H_(j−1) vanishes and the first displayed product follows.

For an elementary abelian shear module over F_p, the second coordinate is an elementary abelian group of dimension dim E_j−dim E_(j−1). Thus **the additional complement data not already present in the ordinary upper-center layer has at most that many F_p digits**; it is itself elementary abelian, regardless of the exponent of the ordinary layer. To compute E_j, intersect the flag matrix space with the linear span of the marked differences ρ(a)−1. The dimension of the ambient flag space alone may overcount if the action representation is small.

This is an exact associated-layer statement about upper centers, not a construction of a finite periodic canonical trajectory or a characterization of all higher canonical kernels.

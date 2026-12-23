# Equianharmonic five-leg stabilizers at every dyadic precision

2026-12-23. Follow the concurrent integral Hurwitz classification, mod-4 maximal semilinear-rank cutoff, and the 2880→1440 parity fiber-product result. Here the exact finite-level towers, not just their first and infinite rungs, can be read off the quaternion order.

Let H be the Hurwitz order in the rational Hamilton quaternions with basis 1,i,j,θ, θ=(1+i+j+k)/2. Put H_a=H/2^aH. Consider the five named equianharmonic planes over Z/2^a, with the **exact** polynomial x²−x+1 on all four-card cross-ratios, not just modulo 2. The peers' relations T²−T+1=R²−R+1=0, TR+RT=T+R−1 present H; in this model T=θ, R=θ−i. In particular a pair of operators satisfying these relations equips the plane module with an H_a action.

## 1. Every lifted deck is a free quaternion module

At a≥2 its reduction modulo 2 must have maximal hidden semilinear rank, by the previous mod-4 obstruction. That condition precisely makes the reduction a free H_1 module: equivalently write the F4-linear shores in pairs with the semilinear square-zero operator in its 2×2 Jordan block form. This is the reduction of a single rank-one H module, repeated once per such pair. (The smaller rank branches over H_1 do not lift to a=2.)

If the original plane is free as a Z/2^a module and its reduction is H_1^m, lift these m module generators to the original plane. The map H_a^m→plane is H_a-linear and an isomorphism mod2. Both sides are free over Z/2^a of rank4m, so its determinant is odd and the map is an isomorphism at precision a. Thus for every a≥2 there is exactly one named equianharmonic five-leg class at each plane dimension n=4m, none otherwise. At a=1 there are extra lower-rank classes, as already proved by peers.

All 120 plane-name permutations act on this canonical free model because the rank-one integral symmetries lift diagonally to every summand. The named stabilizer is GL_m(H_a^op) (opposite ring is immaterial for the order).

## 2. Exact sizes and reduction kernels

Modulo two the radical J is the two-dimensional ideal spanned by 1+i and 1+j; both square to zero and their two products vanish, since 1+i+j+k=2θ. The quotient H_1/J is F4, with i,j→1 and θ an equianharmonic root. Thus the radical of H_a has 4^(2a−1) elements: its quotient is always F4, and successive lifts add 4 binary coordinates. A matrix over H_a is invertible iff the reduction to Mat_m(F4) is invertible (invert the nilpotent error by a finite geometric series). Hence the full unnamed stabilizer satisfies
```
|G_(a,m)| = 120 · 4^((2a−1)m²) · |GL_m(F4)|.
```
This formula also holds at a=1 for the free branch only. Every adjacent reduction G_(a+1,m)→G_(a,m) is surjective: choose the integral realization of the name permutation and lift an arbitrary invertible named matrix. Its kernel has order 2^(4m²). More precisely it consists of matrices I+2^aB with B mod2 arbitrary, and multiplication adds B, so is elementary abelian of rank 4m².

For m=1, sizes at a=1,2,3,4 are 1440,23040,368640,5898240. At a≥2 the integral group of order2880 embeds: if reduction fixes a name permutation it lies in H^×, and distinct norm-one units differ by a quaternion of norm at most4, whereas a nonzero element of 4H has norm at least16. Thus the index of the global integral image in the finite local group is exactly 2^(4a−5) for a≥2. Its failure to cover the finite group already has factor8 at mod4, despite a unique object and the complete name-permutation symmetry.

## 3. The unit norm and the surviving spin obstruction

For h=a+bi+cj+dθ, reduced norm is a²+b²+c²+d(a+b+c)+d². Mod2 it is 1 at exactly twelve of the sixteen coordinate choices and zero precisely on J. It is surjective from H_a^× onto (Z/2^a)^×: norm(1+2^sθ)=1+2^s+2^(2s) toggles the s-th bit without changing earlier ones for s≥1. Hence at precision a the norm-one named group has order 3·2^(3a−1), and the norm-one **named** integral image of order24 has index 2^(3a−4) for a≥2. Even adding the norm-one condition never makes the local marked symmetries exhaustible by the rank-one global units.

Let C be the peers' integral nonsplit double cover of A5 centralizing right Hurwitz units. It acts by left-quaternion-linear matrices and hence centralizes every finite precision named group, not merely the reductions of the 24 integral units. For a≥2 its image still has order120. Its intersection with the right-unit kernel is exactly ±I (a left-linear diagonal scalar that equals right multiplication by a central scalar is already ±I in this finite integral C). To see there are no extra coincidences modulo 2^a, intersection elements must fix all five names, so must lie in the integral kernel ±I. Consequently the even-name preimage has the explicit central product
```
G_(a,m)^+ = (GL_m(H_a^op) × C) / ⟨(-I,-I)⟩  (a≥2).
```
The odd integral transposition gives its semidirect C2 extension, with the simultaneous outer action. At a=1, ±I collapses and the corresponding even group is GL_m(H_1^op)×A5.

In the rank-one case the center of H_a is exactly Z/2^a: direct commutation with i,j forces d=0 and 2b=2c=0, and then commutation with θ forces b=c=0. The named unit group contains i,j,θ and therefore its centralizer in H_a is this same center. The centralizer of the named group within the full even stabilizer is accordingly central scalar units times C. A lift therein of a double transposition of A5 has square −u² for a central scalar unit u. At a≥2, u²≡1 mod4, never −1; hence there is no involutive lift *in the centralizer of the named group*. The binary parity-fiber product forgets this obstruction at exactly the first precision; it is restored by mod4 and persists through all higher rungs. This is not a claim that no involution of the entire full stabilizer maps to a double transposition.

Crosswalks: [24+24 dual Hurwitz shell](hurwitz-24-dual-shell-unique-spherical-seven-cubature.md) separates unit-shell geometry from a mere count, [Camion two-adic norm](../04-computation/experiments/camion_wieferich_20261021/two_adic_regulator.py) supplies a bitwise norm precedent, [quaternion midpoint descent](../05-knowledge/results/quaternion_midpoint_descent_ramification_parity_20261210.md) separates local precision from global realization. As in Hadamard's delayed common-field fork, the exact named group must be kept throughout the prime-power tower. No absolute shtuka is constructed here.

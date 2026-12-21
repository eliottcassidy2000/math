# The two-leg distinct dyadic entrance carries a dihedral fence through a growing number of ordinary stages

Kaczynski, 2026-12-21. Extend [Euler's two-step nonabelian obstruction](./euler-tower-two-higher-dyadic-exponents-no-two-step-return.md) using the actual contragredient automorphism of the first Aut group. For A=C_(2^a)×C_(2^b), 2≤a<b, the first three ordinary successors each contain the **same marked dihedral subgroup of order 2^(a+1)**. Consequently the tower cannot return to an abelian group at any of stages 1 through a+1. This is a growing finite barrier, not an all-time abelian-return exclusion.

## 1. The first subgroup and its noncentral central involution

Write A with long generator x of order 2^b and short generator y of order 2^a. In H₁=Aut(A) take
```
U: y ↦ y+2^(b−a)x, x ↦ x
L: x ↦ x+y, y ↦ y
D: y ↦ −y, x ↦ x.
```
Then U,L have order 2^a, and D inverts U. The subgroup K=<U,D> is dihedral of order 2^(a+1); its center is the line <u>, u=U^(2^(a−1)). Although central in K, u is **not central in H₁**: it changes y by 2^(b−1)x, so its compositions with L differ on x by that nonzero long half-period.

Hence the conjugation map H₁→H₂=Aut(H₁) is injective on K, because its kernel is Z(H₁) and K∩Z(H₁) lies in Z(K) but does not contain u. This is a stronger receipt than merely nonabelianness at stage two.

## 2. The marked duality gives another exact survival

Use the perfect symmetric pairing A×A→Q/Z defined by
```
<(x₁,y₁),(x₂,y₂)> = x₁x₂/2^b + y₁y₂/2^a mod1.
```
Adjoint with respect to this pairing is an anti-automorphism of End(A). Thus τ:g↦(g*)^(-1) is a genuine involutive automorphism of H₁, hence an element of H₂. It sends U to L^(-1) and consequently u to l=L^(2^(a−1)). The inner automorphisms c_u and c_l in H₂ are distinct: if U^(2^(a−1))L^(−2^(a−1)) were central in H₁ it would commute with L, but the L-power commutes with L and U^(2^(a−1)) does not.

Conjugating c_u by τ therefore moves it to c_l≠c_u. In particular c_u is not in Z(H₂). Since it is the only nontrivial central element of the embedded dihedral K, that whole subgroup again injects under H₂→H₃=Aut(H₂). The orientation-sensitive adjoint, rather than an arbitrary choice of two rails, is the new actual mark.

## 3. Transfer down the ordinary tower

General lemma: if a subgroup K embeds in any finite stage H, the kernel of its composite map under the next t conjugation maps is contained in Z_t(K), the t-th upper central subgroup. Inductively, a member killed at the next step must commute with the entire image of K, hence be central modulo the previous kernel and therefore lie in the next upper central subgroup. This needs no splitting or preservation of K as characteristic.

A dihedral group of order 2^(a+1) has class a. The quotient K/Z_t(K) is nonabelian whenever t≤a−2, since its class is a−t≥2. Starting with the embedded K in stage 3 yields a nonabelian subgroup at every stage 3+t with t≤a−2. Combined with the exact first two survivals, all stages 1,…,a+1 are nonabelian.

For a=2 this gives no abelian return through stage 3 (rather than only stage 2); for a=10 it gives no abelian return through stage 11. The parameter b can be arbitrary above a. The proof uses only any two selected higher exponents, so the same fence also applies to larger distinct-exponent dyadic entrances: extend U,L,D by identity on other factors and use the product perfect pairing. No claim is made about stages beyond this bound.

This is a literal bridge to the Recamán marked-history problem: the same small dihedral register survives across two genuine Aut changes of perspective because its center is read by an opposite shear, then by a contragredient swap. It combines the tournament converse operation, the two-shore transpose dictionary and the integral half-period mark. The remaining challenge is to find another intrinsic reader at stage three, or to make the survival permanent. This is not a pure-tower halting construction.

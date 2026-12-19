# Perfect stable quotients split off complete factors of finite automorphism loops

Combine the [common stable retract](https://github.com/eliottcassidy2000/math/blob/3e0623e56f136ff0f37728b4561f2cfc7c8fe65a/research/collatz-automorphism-loop-stable-retract-and-affine-obstructions.md) and [Euler's prime-local action theorem](https://github.com/eliottcassidy2000/math/blob/112dfb5fe59d576a5f4648efce3973bec19322b1/research/euler-automorphism-loop-stable-quotient-prime-local-action.md). In a finite abstract automorphism loop with **perfect** stable quotient L, the quotient is actually **complete**, and it can be removed from the loop:
```
G_i ≅ K_i × L,         K_(i+1) ≅ Aut(K_i).
```
The K_i form a finite abstract loop of nilpotent groups whose own canonical direct limit is trivial. Thus any genuine nonconstant loop with perfect stable quotient would give one with trivial stable quotient, with the same minimal period. No claim is made that such nilpotent loops exist or are excluded.

## Why the stable perfect factor must be centerless and complete

The prime-local action is trivial on each disappearing Sylow factor, since a perfect finite group has no nontrivial p-group quotient. Hence G_i is the direct product K_i×L, with L a complement to the killed subgroup. Every central element of G_i dies at the first inner map. In a product, (1,z) is central for z∈Z(L), but a nonidentity element of the complement cannot be killed. Therefore Z(L)=1.

The factor L is the eventual derived subgroup of K_i×L: the derived series of the nilpotent finite K_i terminates and L is perfect. Thus L is characteristic. Given any automorphism of the product, the image of K_i centralizes the characteristic factor L, and the centralizer is exactly K_i×1 because L is centerless. It follows that
```
Aut(G_i) ≅ Aut(K_i) × Aut(L)
```
and under this decomposition the canonical conjugation map splits as the two factorwise canonical maps. The group Aut(L) is centerless whenever L is centerless: a central automorphism commutes with every inner automorphism, so α(g)=g follows from trivial Z(L).

More directly, for the identification at the very next phase, the killed subgroup K_(i+1) is nilpotent and hypercentral. In a direct product with a centerless factor, the whole hypercenter is in the other factor, by induction on its upper-central series. Thus K_(i+1)⊆Aut(K_i)×1, and the stable quotient L of the next phase has order at least |Aut(L)|. Since Inn(L)≅L embeds in Aut(L), equality holds, and Aut(L)=Inn(L). This both proves completeness and forces K_(i+1)=Aut(K_i)×1. The direct limit on K_i is trivial by its definition as the subgroup eventually killed. Repeating the factorwise statement proves the theorem.

For the period claim, since the perfect L part is characteristic and its centralizer is K_i, two product phases are isomorphic precisely when their K parts are. Conversely adjoining any fixed complete perfect group to a nilpotent loop with trivial stable quotient preserves that period, splits the canonical maps, and gives that group as the stable quotient.

This reduction concerns finite abstract loops and a perfect stable quotient. It is not a reduction from Collatz: it gives no correspondence for positive trajectories or unbounded orbits.

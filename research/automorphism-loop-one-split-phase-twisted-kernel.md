# A single split phase forces every stable phase to split

[The perfect-factor reduction](https://github.com/eliottcassidy2000/math/blob/7f54fa9d52f1c48ecd987193fd5cbcd747125f92/research/automorphism-loop-perfect-stable-factor-complete-reduction.md) removes a perfect stable quotient. The [coprime reduction](https://github.com/eliottcassidy2000/math/blob/90e317dc5afa257b1015bf1640c8f21b2c654b00/research/euler-automorphism-loop-coprime-stable-kernel-factorization.md) removes a quotient with order prime to every killed kernel. Both can be refined at the local interface: **one split phase** already forces the common stable quotient L to be complete and every phase to split. Without coprimality the killed factor follows a twisted recurrence rather than its ordinary automorphism map.

Precisely, suppose one phase of a finite abstract loop admits the decomposition G=K×L, with K its characteristic eventually killed subgroup and L the stable complement. Then every phase has G_i≅K_i×L, and the recurrence is
```
K_(i+1) ≅ Hom(L_ab,Z(K_i)) ⋊ Aut(K_i).
```
The action is the natural one on the central target of the homomorphism. The factor on the right of Hom does not have to be nilpotent for arbitrary K, but in this recurrence it is: each K_(i+1) is a killed subgroup of a finite periodic phase. In addition this recurrence preserves the minimal period: the K_i are intrinsic as the killed subgroups and all the L factors agree.

## Proof by the quotient, then by the shear

A direct complement L has trivial center because Z(G) is killed at the first step. The centralizer of the characteristic K is Z(K)×L; it is characteristic and describes the possible images of L. Thus there is a surjection Aut(G)→Aut(L) induced on G/K (each automorphism of L extends by the identity on K). The next disappearing subgroup is hypercentral. Its image in Aut(L) is hypercentral by surjectivity, hence trivial since Aut(L) is centerless. Consequently Aut(L) is a quotient of the next stable group, of order |L|. Conversely L embeds as its inner automorphism group. The order equality forces Aut(L)=Inn(L), so L is complete.

An automorphism of K×L is now specified by an automorphism of K, an automorphism of L, and a shear L→Z(K). Every homomorphism to that central target factors through L_ab. Inner automorphisms of L act trivially on these homomorphisms, so L splits as a direct factor of Aut(G), and its complementary factor is exactly the semidirect product in the recurrence. The hypercentral killed subgroup lies in the complementary factor, and by stable-quotient orders it is the entire complement. Iterate around the loop.

## A one-phase sufficient criterion

By [prime-local action](https://github.com/eliottcassidy2000/math/blob/112dfb5fe59d576a5f4648efce3973bec19322b1/research/euler-automorphism-loop-stable-quotient-prime-local-action.md), it suffices that **one** killed kernel K have gcd(|K|,|L_ab|)=1. This is weaker than requiring gcd(|K_i|,|L|)=1 at all phases. On phases where primes divide both |K_i| and |L_ab| the shear term is genuine and must not be dropped, even though the full group still splits. If L is perfect or all the shear terms vanish, this reduces to the untwisted nilpotent loop. No assertion is made about existence or the Collatz equivalence.

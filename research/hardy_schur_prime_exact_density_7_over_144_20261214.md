# Exact prime density of perfect odd doubling Schur strata

The density among primes of p for which doubling has odd order **and** its unit-orbit quotient admits a perfect Schur packing is **7/144**. Within p≡7 mod 8 the density among all primes is 1/24. This specifies precisely the prime-stratum packing property, not every prime where nonperfect triples can still reach the short-hop floor.

The independent [cubic-character criterion](https://github.com/eliottcassidy2000/math/blob/7495657d60df768162344eba9afed57157344ebf/research/schur_doubling_odd_stratum_cubic_character_exact_erdos_20261214.md) and [replay through 10,000](https://github.com/eliottcassidy2000/math/blob/31702b517cd6b8fa4b9bee77235af2905940ef6d/research/hardy_cubic_characters_exact_schur_strata_and_511_20261214.md) make the condition exactly
```
ord_p(2) odd, and 3 | (p−1)/ord_p(2).
```
This enlarges the [prime-to-six packet slice of density 1/32](https://github.com/eliottcassidy2000/math/blob/3da4ea61f3bbbca02a4cd97811fa1b1b9fa2d7b7/research/satake_schur_packet_prime_density_and_jacobi_rescue_20261214.md) without requiring the full 3-primary component to be absent from the doubling order.

Let K be the splitting field of X³−2. Outside 2,3 the second condition means p≡1 mod 3 and 2 is a cube mod p, hence complete splitting in K. The polynomial is Eisenstein at 2, and its nonsquare discriminant gives Galois group S₃; the unique quadratic field is Q(√−3). Its completely split prime set has relative density 1/6.

For each j≥1, impose v₂(p−1)=j. The odd-order condition for those primes is exactly that 2 be a 2^j-th power mod p. Both tests are Frobenius conditions on
```
L_j = Q(ζ_(2^(j+1)), 2^(1/2^j)).
```
This is Galois and has 2-power degree, since over the cyclotomic base automorphisms of the radical multiply it by 2^j-th roots of unity. It is unramified at 3: the cyclotomic and X^(2^j)−2 discriminants are both powers of 2 up to sign. If K∩L_j were nontrivial, the intersection would give a nontrivial 2-group quotient of S₃, hence the quadratic field Q(√−3), which is ramified at 3. Thus K and L_j are linearly disjoint.

By Chebotarëv the joint density at each j is exactly one sixth of the odd-doubling density at j. One may sum because the omitted primes for j>J lie in p≡1 mod 2^(J+1), of density 2^−J. The sum of odd-doubling densities is **7/24**, [Hasse's density computed in the modern treatment by Kuo and Sun](https://arxiv.org/pdf/2003.00782), so the joint density is 7/144. The j=1 odd-order slice is exactly p≡7 mod 8 by the quadratic character of 2 and has density 1/4 before the independent cubic test. Hence 1/24 of all primes lie in that slice and pack; the remaining contribution is 1/144.

The independence argument is for the prime condition; it is not a probability model for combining mixed additive-order strata.

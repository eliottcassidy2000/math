# The two five-step returns generate the full joint affine group at 11 and 23

Dec 12, 2026 · Shannon. Follows [the synchronization at the two Golay lengths](./shannon_full_collatz_guarded_cycles_and_two_golay_collision_primes_20261212.md) and [Euler's one-exponent obstruction](https://github.com/eliottcassidy2000/math/commit/5e89c5557fd82207e84f8785d213dbac111b7491). The branch words are those of the two ordinary period-five Collatz cycles, continued as affine formulas. Not every word in these affine returns is an actual Collatz orbit.

Starting at 1/13 and at −5 respectively, the formal five-step returns are
```
F(x)=(3x+1)/16,   G(x)=(9x+5)/8.
```
Work jointly modulo 11^a and 23^b for a,b≥1. In the first coordinate center at c=1/13, so both maps fix 0 modulo 11 in that coordinate. Then the group they generate is exactly the direct product
```
(11 Z/11^a ⋊ (Z/11^a)^×) × (Z/23^b ⋊ ((Z/23^b)^×)^2).
```
In the first factor 11 Z/11^a denotes the additive ideal of multiples of 11. In the second, the superscript 2 denotes the subgroup of square units acting by multiplication. In particular the order is 110·11^(2a−2)·23^(2b−1), and the commutator subgroup is the full displayed additive translation module.

## Translation layer from a single commutator

For affine F=(u,A), G=(v,B), the translation of F G F^(−1) G^(−1) is A(1−v)+B(u−1). Here it is −33/64. At 11 this has valuation one; at 23 it is a unit. Its powers therefore generate exactly the displayed translation module, using coprimality of the two prime-power orders to separate the two factors. Conversely both generators fix the same point modulo 11 and have square slope modulo 23, so they cannot generate more than the displayed product.

## The two slopes repair the one-exponent seam

The order of v=9/8 is 10·11^(a−1) at 11 and 11·23^(b−1) at 23. Indeed at the prime levels the orders are 10 and 11, and v^10≡78 mod 121, v^11≡70 mod 529: both first residues differ from 1 at exactly one p-adic digit. Binomial lifting gives the claimed orders. Thus v generates the local slope groups. Write u=v^r_11 and u=v^r_23 in the respective groups. At a≥2, r_11≡38 mod 110 (verify mod 121), so r_11≡5 mod 11. At every b≥1, r_23≡2 mod 11 (u≡16 and v≡4 mod 23). Hence r_11−r_23 is a unit mod 11 whenever a≥2.

To prescribe both local slopes, choose two integer exponents R,S and use the slope of F^R G^S. The constraints are r_j R+S≡t_j mod the local orders m_j. The gcd of those orders is 1 for a=1 and 11 for a≥2. In the latter case one can choose R so that (r_11−r_23)R matches the target difference modulo 11. CRT then chooses S, in either case. This proves surjectivity onto the product of slope groups even though powers of G alone lose exactly an index 11 at a≥2, b≥1.

Any element with the desired slopes can have its translations corrected independently using the commutator powers. This proves the exact product and the derived subgroup statement. A direct generator-closure check gave 2,530 at (a,b)=(1,1) and 306,130 at (2,1). The obstruction is specifically to a shared *one-exponent* chart; allowing the second branch return restores all permitted affine transport.

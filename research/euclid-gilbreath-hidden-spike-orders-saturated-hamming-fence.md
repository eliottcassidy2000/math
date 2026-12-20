# Saturated hidden-spike orders have density zero

[Cauchy's five-spike example](https://github.com/eliottcassidy2000/math/blob/e304b86902dc043025c8ec05767bee6a6fe5926f/research/cauchy-gilbreath-five-hidden-spikes-full-cap-ten-fence.md) reaches the full cap-ten depth fence with every proper subset invisible. How often can a full-length construction even hide every singleton? The necessary condition has a sharp, finite Hamming-weight bound, so such orders are sparse.

For cap ten write B=75 (one plus the maximal arm length); for cap twelve write B=165. At full length with k spikes the depth is D=Bk+B−2, and all arms are maximal, placing spikes at Bj−1, 1≤j≤k. A single spike survives exactly if its position is a binary submask of D (reduce the zero-background folds to Rule 90 multiplied by the spike height). Consequently all singletons vanish exactly if the subset sums of the powers of two appearing in D miss B−1 modulo B. There are no extraneous positions: every nonnegative integer ≤D in residue B−1 is a spike position.

**Sharp Hamming bound.** If all singletons are invisible then popcount(D)≤B−2. Equality holds exactly when all B−2 set bits have indices divisible by 20. In particular, for D<2^L, the number of saturated cap-ten orders k with all singletons hidden is

    binom(ceil(L/20),73) + O(L^72).

For cap twelve replace 73 and 72 by 163 and 162. These counts are for the singleton test, not for the existence of an irreducible interaction of order k. They show that the necessary test alone excludes a density-one set of spike orders from a full-depth irreducible construction.

## Proof

Modulo B every 2^b is a unit. For any nonempty proper set S in the residue circle and unit u, adding u as an option strictly enlarges S: otherwise S+u=S and a cyclic orbit under u would fill the circle. Starting from {0}, each bit therefore adds at least one residue until the circle is full. B−1 bits suffice for full coverage.

If B−2 bits leave a missing residue, every addition must increase size by exactly one, in **every processing order**, since otherwise the final set would be full. Start with any pair of bits. Their subset sums 0,u,v,u+v have three distinct values only if u=v or u=−v. The two moduli both have ord_B(2)=20 and −1 is not a power of 2 modulo B: the only possible exponent modulo 20 would be 10, but 2^10≡1 mod 3. Hence all bit powers equal one unit u. Since D≡B−2 and there are B−2 bits, (B−2)u≡B−2 forces u=1 (B is odd). Conversely if all bit powers equal 1 and there are B−2 bits, the sumset is exactly {0,1,…,B−2}, missing the specified residue. Equality cases have D>B−2 automatically and correspond to positive k. Count the L bit locations congruent to zero modulo 20, and bound all lower popcounts by the sum of binomial coefficients through B−3.

This gives an arithmetic obstruction at the saturated wheel fence. It neither rules out interactions at shorter depths nor addresses whether the words occur on actual consecutive primes.

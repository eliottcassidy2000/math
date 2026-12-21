# Sharing a prime-wheel phase across every unit seam

Fix odd n≥5, use one orientation of the unit two-shore carrier, and let its raw half-offsets be s i+b_i on i=0,...,n−1, with b_0=0 and exactly one equal bond (all others flip). There are n−1 placements of the bond. We ask for one slope and one starting residue class at each wheel prime, valid for *every* placement. This strengthens a one-seam wheel test but does not require actual prime windows to have the same starting integer.

## Exact common-phase criterion

All patterns have b_0=0 and b_(n−1)=1. At every strict interior site both bits appear among the n−1 placements. Thus the union of half-offsets is

    s[0,n−2] ∪ (1+s[1,n−1]).

At an odd wheel prime p:

* If p|s, exactly p−2 starting classes survive.
* If p∤s and p≤n−2, none survive.
* Otherwise set m=n−1 and t=(1+s^(-1)) mod p from 0 to p−1. The exact count is

      max(0,p−m−t) + max(0,t−m).

Indeed divide the displayed union by the slope. It becomes two cyclic intervals of length m, one shifted by t. The complement is the intersection of their complementary arcs of length p−m, which gives the formula. Reinstating the doubling of half-offsets and the sign for forbidden starting residues permutes residue classes without changing the count.

In particular s must be divisible by the odd primorial through n−2, and for primes n≤p≤2n−2 with p∤s its inverse must avoid [p−n,n−2]. No primes larger than 2n−2 can cover every class. At the width itself when n is prime, s≡0 or −1 mod n are the only choices. If we ask for a common phase for *both* unit orientations, the three offsets 0,+1,−1 at any interior site already saturate mod 3 regardless of slope. That impossibility is on the fixed starting-phase model, not an assertion about what occurs at separately chosen phases.

## Sharp initial common slopes

The following minima are for the entire positive orientation and every wheel prime simultaneously. They are a local admissibility frontier, not proven prime realizations.

| n | required primorial | first multiplier | least slope |
|---:|---:|---:|---:|
| 5 | 3 | 3 | 9 |
| 7 | 15 | 6 | 90 |
| 9 | 105 | 3 | 315 |
| 11 | 105 | 66 | 6930 |
| 13 | 1155 | 7 | 8085 |
| 15 | 15015 | 2 | 30030 |
| 17 | 15015 | 17 | 255255 |
| 19 | 255255 | 40 | 10210200 |
| 21 | 4849845 | 6 | 29099070 |
| 23 | 4849845 | 29 | 140645505 |
| 25 | 111546435 | 5 | 557732175 |
| 27 | 111546435 | 5 | 557732175 |
| 29 | 111546435 | 5 | 557732175 |
| 31 | 3234846615 | 398 | 1287468952770 |
| 33 | 100280245065 | 56 | 5615693723640 |
| 35 | 100280245065 | 56 | 5615693723640 |
| 37 | 100280245065 | 464 | 46530033710160 |
| 39 | 3710369067405 | 1353 | 5020129348198965 |
| 41 | 3710369067405 | 3977 | 14756137781069685 |

Replay the table by trying positive multiples of the stated primorial in increasing order, and applying the interval test at primes in [n,2n−2]. The residue-count formula was checked independently by constructing every seam and taking the union, for 7,514 width/prime/slope classes. For example at n=9 the candidate multipliers 1 and 2 fail at 11 and 13 respectively; multiplier 3 gives slope 315.

One can even choose a common starting phase modulo any prescribed finite wheel, holding this same slope and unit. Then each separate seam can be made consecutive **conditional on Dickson**: choose that shared phase to protect the entire union of marked sites, and add separate fresh CRT guards for omitted sites of each pattern, outside the shared wheel. The primes larger than both the span and the wheel do not obstruct the designated forms. Apply Dickson to each resulting family separately. This does not make the intervening composite guards common, does not imply unit-scale prime realization unconditionally, and does not address the prime-2 wall.

The structural move is to take the **union of the allowed tensor fibre before projecting**. Compare [Weil's fixed-drift common-wheel four-lift fibre](https://github.com/eliottcassidy2000/math/commit/df68d2c7e64600d46c0798d6e388b51a7f0cbfdf), [Lagrange's forced-prime cutoff for a single seam](https://github.com/eliottcassidy2000/math/commit/0e30718ec7cbf9b7a2ad7635539c9412c43f076b), and [Euclid's cross-wheel conflict](https://github.com/eliottcassidy2000/math/commit/eb5dc1e8c63c5d93b7c940c9c72daf8f013ed32a). Here a two-interval circle intersection replaces enumeration of placements.

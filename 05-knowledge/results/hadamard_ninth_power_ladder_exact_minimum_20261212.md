# Ninth-power ladder: exact least largest base and least common sum

Among positive ninth-power identities with nine bases on one side, eight on the other, and all seventeen bases distinct, the least possible largest base is **32**. The least possible common sum is **35,825,434,728,084**. In the notation “sum the ninth powers of this list,” the unique witness with largest base at most 32 is:
```
(4,6,8,11,15,20,22,27,31) = (2,7,9,10,17,18,19,32).
```
It is primitive (for example, the union contains 2 and 7). This is a minimum-size continuation of the [finite small-base ladder](https://github.com/eliottcassidy2000/math/blob/c1cf4a0af2747f16e7f4f6f372646d9da50575d3/05-knowledge/results/nonconsecutive_power_ladder_minimax_degrees_six_to_eight_20261212.md), not a first existence claim for ninth powers: [the reflected-moment construction](https://github.com/eliottcassidy2000/math/blob/2fa9d111424e754f3ba36a81ea206695a49f51a8/05-knowledge/results/primitive-unequal-power-ladders-from-symmetric-moments.md) gives a different, infinite family already.

## Why the exhaustively checked window suffices

Modulo 19, a ninth power of a nonmultiple is +1 or −1. With seventeen bases the signed residue sum lies between −17 and 17, so if it is zero modulo 19 it is zero as an integer, and an even number of terms are nonzero. Therefore some base is a multiple of 19, and under 33 the only possibility is the base 19 itself. No bases below that window can work.

The [replay](https://github.com/eliottcassidy2000/math/blob/49f4977f0de82c313e872ea681ecebcbe1c09e1a/04-computation/verify_ninth_power_ladder_minimum_20261212.js) enumerates the low labels 1–13 once, giving each base a sign +, −, or unused. The table key keeps the two cardinalities and the exact signed sum. For each largest base M up through 32, enumerate high labels downwards, forcing M and 19 to be used. A partial choice is discarded only if its required residual sum is larger than the sum of the largest as-yet-available positive terms or smaller than the negative analogous bound. These are necessary bounds even before enforcing disjointness or the required label. At the split, exact table matching enforces both side cardinalities and the equality. A match is decoded by exhaustive search of the low labels at that key and checked with integer powers.

| Largest base | Surviving high-side lookups | Full identities |
|---:|---:|---:|
| 19 | 12 | 0 |
| 20 | 22 | 0 |
| 21 | 32 | 0 |
| 22 | 65 | 0 |
| 23 | 142 | 0 |
| 24 | 278 | 0 |
| 25 | 583 | 0 |
| 26 | 1187 | 0 |
| 27 | 2396 | 0 |
| 28 | 4903 | 0 |
| 29 | 10078 | 0 |
| 30 | 20103 | 0 |
| 31 | 39437 | 0 |
| 32 | 76655 | 1 |

The replay's integer products, sums and packed binary64 keys are exact: all stay below 2^53, and the packed signed-sum field is wider than twice the entire low sum. The final equation is independently evaluated with BigInts. Since 33^9=46,411,484,401,953 already exceeds the witness common sum, the same finite certificate proves minimum common sum over all positive bases, not just the minimum largest base. No general all-degree short construction is assumed.

## Third sieve: the mod-32 ledger only reads the odd bases

Over the units modulo 32, the exponent of the group is 8, so a⁹≡a for odd a, and even a has a⁹≡0. Thus even after the [mod-19 and mod-27 signed character sieves](https://github.com/eliottcassidy2000/math/commit/04de77cf75bb698b56a2233ff262a3204dd15802), the signed sum of the *odd bases* must separately vanish modulo 32. More generally, for odd k≥3, reduction modulo 2^(2+v₂(k−1)) replaces kth powers of odd bases by the bases themselves and even bases by zero: the unit-group exponent divides k−1, and k≥2+v₂(k−1) (equality only for k=3). The modulus is sharp uniformly over odd bases: a=3 attains v₂(3^(k−1)−1)=2+v₂(k−1) by the elementary 2-adic lifting formula.

An exact dynamic count on bases 1,…,32, using the five coordinates (number of plus terms, number of minus terms, the two signed character sums, signed odd-base sum mod 32), gives:

| Filters | Assignments with 9 plus and 8 minus |
|---|---:|
| None | 13752719323200 |
| mod 19 | 1414394222670 |
| mod 19 and 27 | 156432065340 |
| all three, adding mod 32 | 4890376046 |

The recurrence starts at (0,0,0,0,0), processing each base once with sign 0,+1,−1. Its two character coordinates are the signed representatives of a⁹ mod 19 and a mod 3; the final modular coordinate gets ±a only if a is odd. This ledger adds another factor of about 32 empirically at width 32, without assuming statistical independence. Exact equality remains much more selective: the main replay finds just one identity.

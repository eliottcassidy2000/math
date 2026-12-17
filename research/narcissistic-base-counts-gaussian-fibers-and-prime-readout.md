# The fifteen narcissistic counts: digit strata, Gaussian fibers, and the twin-count analogy

The sequence supplied by Eliott is the number of **positive** Armstrong/narcissistic numbers by base, starting at base 2. These are base-wise counts, not an ordered list of base-ten fixed points. A number with d digits is fixed when it equals the sum of its digits to the d-th power. The supplied counts agree with the [Winter/Myers lists](https://www.deimel.org/rec_math/dik2.htm) except at base 15: [OEIS A161952](https://oeis.org/A161952) has 202 positive entries, or 203 if zero is included. The other bases in this table exclude zero. The published lists include [201 in base 13](https://oeis.org/A161950) and [293 in base 16](https://oeis.org/A161953). We use those published full censuses as inputs, not a fresh exhaustive search of long digits.

## All terms, with the digit-length layers separated

“Bases of the count itself” lists **nontrivial** (multidigit) Armstrong realizations of the integer in the Count column. Bases above that integer make it one digit and are not counted. These entries are checked by exact digit evaluation over 2≤b≤N. The one-digit contribution to each census is always b−1. The two-digit column follows from the Gaussian formula below, without accessing the long lists.

| Base | Count | Count factorization | Change from preceding base | Two-digit count | Three or more digits | Bases of the count itself |
|---:|---:|---|---:|---:|---:|---|
| 2 | 1 | unit | — | 0 | 0 | none |
| 3 | 5 | 5 | +4 | 2 | 1 | 3 |
| 4 | 11 | 11 | +6 | 0 | 8 | none |
| 5 | 17 | 17 | +6 | 2 | 11 | 3, 13 |
| 6 | 30 | 2·3·5 | +13 | 0 | 25 | none |
| 7 | 59 | 59 | +29 | 4 | 49 | none |
| 8 | 62 | 2·31 | +3 | 2 | 53 | 4 |
| 9 | 58 | 2·29 | -4 | 2 | 48 | 17 |
| 10 | 88 | 2^3·11 | +30 | 0 | 79 | none |
| 11 | 134 | 2·67 | +46 | 2 | 122 | 7 |
| 12 | 87 | 3·29 | -47 | 2 | 74 | none |
| 13 | 201 | 3·67 | +114 | 6 | 183 | none |
| 14 | 103 | 103 | -98 | 0 | 90 | none |
| 15 | 202 | 2·101 | +99 | 2 | 186 | none |
| 16 | 293 | 293 | +91 | 0 | 278 | 138 |

The declines 62→58, 134→87, and 201→103 come predominantly from the higher-digit layer, which changes by −5, −48 and −93 respectively. The two-digit layer stays at 2 in each of the first two drops, and falls from 6 to 0 in the third; the one-digit layer always gains one. The largest gain in this prefix, 87→201, includes a gain of 109 in the longer layer. Among the count values, only 5,17,62,58,134,293 are themselves nontrivial Armstrong numbers: examples are 17=122 in base 3 and 14 in base 13, 62=332 in base 4, 58=37 in base 17, 134=251 in base 7, and 293 has digits (2,17) in base 138. These are equalities in the indicated digit systems, not equalities of census mechanisms across bases.

## Two digits are a Gaussian comparison, with a sharper primitive read

For leading digit a and last digit d the equation is a(b−a)=d(d−1), or
```
(2a−b)²+(2d−1)²=b²+1.
```
This recovers the classical two-digit count τ(b²+1)−2: [Deimel/Winter's Armstrong notes](https://deimel.org/rec_math/dik1.htm) record the leading-digit reflection, and [the published two-digit identity](https://en.wikipedia.org/wiki/Narcissistic_number) is the same divisor count. Indeed choose positive odd v=2d−1 and u=2a−b of the required parity. For even b exactly half of the signed ordered sums of two squares put their even coordinate at u; for odd b both coordinates are odd. Restrict to v>0 and remove the two boundary values (u,v)=(±b,1). Every other allowed representation gives a legal pair of digits. The sum-of-two-squares formula gives the count stated.

For the **primitive** read require gcd(2a−b,2d−1)=1. Let ω_o(b²+1) be the number of distinct odd prime divisors of b²+1. By Gaussian unique factorization all of the power of each split prime must go to one side or its conjugate in a primitive representation. Thus the primitive two-digit count is 2^{ω_o}−2 for even b, and 2^{ω_o+1}−2 for odd b. For even b, each unordered noncanonical primitive representation gives exactly *two* digit fixed points (the u sign pair); by Euclid's map those are two orientations attached to the same primitive Pythagorean hypotenuse b²+1. Consequently for b=2^{2^k}, a nontrivial primitive two-digit fixed point exists **iff** the Fermat number b²+1 is composite. This is the same obstruction sought in the [Fermat orientation and Berggren ladder note](https://github.com/eliottcassidy2000/math/blob/6bea75d9c3cb7b9354aafe9d642a1556e4a5a489/05-knowledge/results/fermat_orientation_cubic_moore_transition_20261209.md), and an independent digit read of the [marked apex-density Fermat bit](https://github.com/eliottcassidy2000/math/blob/b90648492bdadb3802987f1ec709a1aaf0d872a9/research/gilbreath-apex-density-ratios-read-fermat-and-prime-mask.md). It does not decide Fermat primality or prove that the five known examples exhaust the primes.

## What carries to Hardy–Littlewood

At every multidigit length, the fixed points ending in digit 0 pair exactly with the adjacent fixed points ending in digit 1: increasing the last digit by one increases the number and its digit-power sum by one, with neither carry nor change of length. Therefore the **signed** 0-versus-1 count on any integer interval is bounded by endpoint pairs cut by that interval. This is a concrete carry-aware cancellation, and losing the units mark hides it. It is analogous to keeping a named start in the twin windows, not a relation asserting that prime starts pair this way. On primes the unknown input still is the [root-conditioned signed Chowla sum](https://github.com/eliottcassidy2000/math/blob/795ad775e74b64bda13b8f2ffb7cdfef1b55d1ed/research/hardy-littlewood-twin-deficit-from-root-conditioned-chowla-level.md) or another equivalent aggregate. The lesson used in the proof program is to freeze the correct stratum, retain the endpoint mark through a change of coordinates, and compare counts only after that exact transport. The raw numerical coincidences do not transfer any cancellation.

Archive sources deliberately separate carriers: the [998001 marked carry lift](https://github.com/eliottcassidy2000/math/blob/553dd1014cab558bf86b8a072a21570b11cf13b1/05-knowledge/results/decimal_998001_complement_lift_and_digit_cubes_20261209.md) uses digit blocks but is not this fixed-point map; the [Golay centroid atlas](https://github.com/eliottcassidy2000/math/blob/0334258e97e47bd3c21cbca3dd9a3df990033fc6/05-knowledge/results/hardy_golay23_projective_centroids_pants_torsion_20261212.md) records 103 as a Hamiltonian-path count, not a base-14 census; [the 203-slot signed endpoint bank](https://github.com/eliottcassidy2000/math/blob/553dd1014cab558bf86b8a072a21570b11cf13b1/research/fermat_mixed_endpoint_203_small_slots_two_neutral_moves.md) is a third numerical match from a different mechanism. In particular 88 is the positive decimal census, not a claim that 88 is a decimal Armstrong number.

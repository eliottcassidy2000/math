# Armstrong radix-count atlas, bases 2–16

These are the numbers of **positive narcissistic numbers in successive bases**, not a list of decimal narcissistic numbers. A base-b number with k digits is narcissistic when it equals the sum of the k-th powers of those digits. Counts come from [Dik Winter’s exhaustive radix table](https://mail.deimel.org/rec_math/dik2.htm); [his original discussion](https://deimel.org/rec_math/dik1.htm) and the archive’s independent check through base six in the [radix-carry and tournament orbit dictionary](https://github.com/eliottcassidy2000/math/blob/553dd1014cab558bf86b8a072a21570b11cf13b1/05-knowledge/results/radix_carry_moments_and_tournament_orbit_dictionary_20261205/README.md) give provenance. Zero is excluded; every base contributes b−1 positive one-digit fixed points. The last two columns deliberately distinguish fixing the radix from fixing the counted value.

| Radix b | Positive count N | Multidigit count | Factorization of N | Aliquot s(N) | Two-digit points in radix b (decimal values) | Is N itself two-digit narcissistic in any radix? |
|---:|---:|---:|---|---:|---|---|
| 2 | 1 | 0 | 1 | 0 | none | none |
| 3 | 5 | 3 | 5 | 1 | 5, 8 | base 3, digits (1,2) |
| 4 | 11 | 8 | 11 | 1 | none | none |
| 5 | 17 | 13 | 17 | 1 | 13, 18 | base 13, digits (1,4) |
| 6 | 30 | 25 | 2 · 3 · 5 | 42 | none | none |
| 7 | 59 | 53 | 59 | 1 | 10, 25, 32, 45 | none |
| 8 | 62 | 55 | 2 · 31 | 34 | 20, 52 | none |
| 9 | 58 | 50 | 2 · 29 | 32 | 41, 50 | base 17, digits (3,7) |
| 10 | 88 | 79 | 2^3 · 11 | 92 | none | none |
| 11 | 134 | 124 | 2 · 67 | 70 | 61, 72 | none |
| 12 | 87 | 76 | 3 · 29 | 33 | 29, 125 | none |
| 13 | 201 | 189 | 3 · 67 | 71 | 17, 45, 85, 98, 136, 160 | none |
| 14 | 103 | 90 | 103 | 1 | none | none |
| 15 | 203 | 189 | 7 · 29 | 37 | 113, 128 | none |
| 16 | 293 | 278 | 293 | 1 | none | base 138, digits (2,17) |

## A self-reference check that depends on digits

For a fixed integer N, enumerate the **ordered** positive representations N=a²+c² with c≥2. A representation gives a two-digit narcissistic number in some base precisely if a divides c(c−1), when b=a+c(c−1)/a. Then b>a and b>c automatically: a²−ac+c²−c≥3c²/4−c>0 in that range. Conversely any two-digit solution has c≥2 and this unique radix. Among the 15 displayed counts, **exactly 5, 17, 58 and 293 themselves are two-digit Armstrong numbers in some base**. Their radices are 3, 13, 17 and 138. In particular five comes full circle: base 3 both has five positive fixed points in its complete census and represents the value five as 12₃.

This inverts the other axis from the [Gaussian circle and local sieve law](https://github.com/eliottcassidy2000/math/blob/1a5d20be595d4e0b492dc51bfb54c18d4872343e/research/narcissistic-two-digit-gaussian-seam-and-prime-obstruction.md): fixing b varies points on one circle; fixing N varies ordered representations and determines a radix from each. A Gaussian representation alone need not pass the digit-division test.

## Where the older work meets this list

- **1, 5, 11, 17.** The 1 in base 2 is all one-digit; base 4 has no doublet even though it has eight multidigit points. The prime count values 5 and 17 are Fermat primes and norms 2²+1 and 4²+1; they are counts for different radices. The value 11 is 3 mod 4 and fails the two-square test. In the [small-modulus Gilbreath mask model](https://github.com/eliottcassidy2000/abstract-structures/blob/25beee2bd7192c4f4ef7923f9ebe991102349871/research/gilbreath-four-mask-modulus-first-three-four-read-threshold.md), 11 and 17 label the first common moduli for respectively four and three reports under one error. Those are shared numerals, not equal counting problems.
- **30, 59, 62, 58.** The base-6 count is 2·3·5, has σ(30)=72, and s(30)=42, connecting literally by aliquot to the value in the [20–41–42 divisor-clock study](https://github.com/eliottcassidy2000/math/blob/6bea75d9c3cb7b9354aafe9d642a1556e4a5a489/05-knowledge/results/aliquot_20_41_42_equivariant_comparison_and_rank_budget_20261209.md), not to its clock action. 59 starts the twin pair (59,61); the small-mod-20 bank also has a [59-report primitive block](https://github.com/eliottcassidy2000/math/blob/f906a8cdbb22ddf47d9b06e7f09a7bc3a340efad/research/gilbreath-mod-twenty-primitive-slope-and-optimal-bank-polytope.md), a separate occurrence. 62=2(2⁵−1) and 58=2·29 send aliquot to 34 and 32; the former is Fibonacci, the latter dyadic. The inverse digit test distinguishes them: 31≡3 mod 4 bars 62; 58=3²+7² lifts at radix 17.
- **88, 134, 87.** The decimal total 88 equals the number of seven-vertex self-converse tournament classes, as already analyzed in the carry archive. The two terms of the weighted tournament fixed-point calculation are 256/3 and 8/3; the digit count uses a different quotient and there is no identified alignment. The value 134 is itself a base-7 fixed point, 251₇=2³+5³+1³, although it is a count at radix 11. This is a genuine cross-radix digit identity, but not two-digit. The value 87=3·29 pairs with 58=2·29. Its aliquot sum is 33, while 134 and 201 are a second pair with common factor 67 and the same 2:3 ratio.
- **201, 103, 203, 293.** 201=3·67 and 203=7·29 are distinct, but the base-13 and base-15 totals both leave **189** after removal of one-digit entries; their aliquot sums 71 and 37 separate them immediately. The value 103 ends the twin pair (101,103) and is 3 mod 4, so cannot return as a two-digit fixed point in any radix. 293=17²+2² does return, and the same square pair gives the old primitive Pythagorean triple (285,68,293) in the [13–293 Pell splice and tournament audit](https://github.com/eliottcassidy2000/math/blob/6bea75d9c3cb7b9354aafe9d642a1556e4a5a489/05-knowledge/results/prime_pair_13_293_even_leg_triangle_20261204/README.md). The ordering is (2,17) for digit division and (17,2) for standard Euclid parameters. This is exact geometric reuse. The archive also has a tournament with 293 Hamiltonian paths, but no bijection to the radix-16 census is known.

The digit histogram computes one proposed integer and replays it; passing modular projections is only a filter. The two-digit sector is where replay collapses to an analytic dictionary. Its average is computable, yet its even-radix absences are exactly prime square-plus-one values, still an open infinitude problem. In the Hardy–Littlewood deficit route, the analogous remaining step is the global prime count after reconstructing the marked local sieve; the sequence does not supply that count.

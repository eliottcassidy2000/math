# Armstrong counts by radix: an exact digit wheel and the mark it loses

[Dik Winter's complete table for bases 2–16](https://www.deimel.org/rec_math/dik2.htm), with the [decimal catalog](https://oeis.org/A005188) and the [base-16 catalog](https://oeis.org/A161953), gives the counts below. These are counts of **positive** base-b narcissistic numbers, including all b−1 nonzero one-digit numbers. If zero is included, add one to each total. The table is a decomposition of an independently sourced enumeration, not a new exhaustive enumeration at the largest bases.

The archive's [radix carries and tournament orbit dictionary](https://github.com/eliottcassidy2000/math/blob/553dd1014cab558bf86b8a072a21570b11cf13b1/05-knowledge/results/radix_carry_moments_and_tournament_orbit_dictionary_20261205/README.md) derives the exact histogram-candidate replay, gives independent exhaustive results through base 6, and explains the independent order-seven tournament occurrence of 88. Here we determine exactly which prime-power filters survive in the first digit-sum wheel, and exhibit the first positional mark that wheel forgets.

| Base b | Positive count | Count factored | One digit | b²+1 factored | Two digits | Three or more | Free length period L_b |
|---:|---:|:---|---:|:---|---:|---:|---:|
| 2 | 1 | 1 | 1 | 5=5 | 0 | 0 | 1 |
| 3 | 5 | 5 | 2 | 10=2·5 | 2 | 1 | 1 |
| 4 | 11 | 11 | 3 | 17=17 | 0 | 8 | 2 |
| 5 | 17 | 17 | 4 | 26=2·13 | 2 | 11 | 1 |
| 6 | 30 | 2·3·5 | 5 | 37=37 | 0 | 25 | 4 |
| 7 | 59 | 59 | 6 | 50=2·5^2 | 4 | 49 | 2 |
| 8 | 62 | 2·31 | 7 | 65=5·13 | 2 | 53 | 6 |
| 9 | 58 | 2·29 | 8 | 82=2·41 | 2 | 48 | 1 |
| 10 | 88 | 2^3·11 | 9 | 101=101 | 0 | 79 | 2 |
| 11 | 134 | 2·67 | 10 | 122=2·61 | 2 | 122 | 4 |
| 12 | 87 | 3·29 | 11 | 145=5·29 | 2 | 74 | 10 |
| 13 | 201 | 3·67 | 12 | 170=2·5·17 | 6 | 183 | 2 |
| 14 | 103 | 103 | 13 | 197=197 | 0 | 90 | 12 |
| 15 | 203 | 7·29 | 14 | 226=2·113 | 2 | 187 | 6 |
| 16 | 293 | 293 | 15 | 257=257 | 0 | 278 | 4 |

The final column is L_b=lcm_{p divides b−1}(p−1), with empty lcm 1. It governs the **squarefree** part of the digit-sum wheel: every prime in b−1 is blind exactly at digit lengths k≡1 mod L_b. The full modulus need not be blind there.

## The two-digit sector has a complete global answer

For a two-digit word xy, 1≤x≤b−1 and 0≤y<b, the condition is x(b−x)=y(y−1), or
```
(2x−b)² + (2y−1)² = b²+1.
```
Write M=b²+1. Each odd prime factor of M is 1 mod 4 since b is a square root of −1 there. If b is even, M is odd; among its 4τ(M) signed ordered square representations, exactly half have the first coordinate even, by swapping coordinates, and half of those have the second coordinate positive. If b is odd, M≡2 mod 8 has exactly one factor of 2, both coordinates are odd, and positive second coordinates leave 2τ(M/2)=τ(M) choices. In either case, the two out-of-range representations (±b,1) must be removed. No others are out of reach: the first coordinate has |u|≤b, the second obeys 1≤v≤b, and these bounds with the required parity give the digit ranges after removing u=±b. Thus there are exactly τ(b²+1)−2 two-digit solutions, as also recorded in [the two-digit enumeration](https://oeis.org/A248970). The involution x↔b−x is visible on the actual words.

This exactly isolates where the counts are not explained by a clean local factorization. Base 16 has no two-digit solution because 257 is prime, but it has the largest count in this table, all 278 nonsingletons having at least three digits. Bases 13 and 15 have *the same 189 nonsingletons* despite totals 201 and 203, and split those nonsingletons as 6+183 and 2+187 respectively. The one-digit offset alone makes the grand totals two apart. Neither total is prime (201=3·67 and 203=7·29).

## Exact blind factors of the digit-sum wheel

For k≥2 and digits d_i, the fixed-point defect is
```
D = sum_(i=0)^(k−1) (d_i^k−b^i d_i).
```
Modulo q=b−1 it is the sum of local increments v_d=d^k−d. Let g=gcd(q,v_0,…,v_(b−1)). Then
```
g = product_(p|b−1, p−1 divides k−1) p.
```
Indeed mod p every digit class is present. The identity d^k=d on every class is equivalent to p−1 dividing k−1 by the cyclic unit group. If p²|q, the digit p is available and v_p=p(p^(k−1)−1) has valuation exactly one. Thus no squared prime divides g, including at a length when every squarefree factor is blind. This explains the last column of the table; for example, base 9 has L_b=1 while 8 never divides g at k≥2. At k=1 the entire defect is identically zero, a separate case.

The formula is also an exact reachable-state theorem. All defects modulo q belong to the subgroup gZ/qZ, of size q/g. For the specified length k, the increments generate exactly that group. In the directed graph of increments, a shortest walk from zero to a given residue visits no vertex twice, hence has length at most q/g−1. A leading digit 1 contributes zero and padding with digit 0 contributes zero. If k≥q/g, every residue in the subgroup occurs as the defect of a genuine k-digit word. This is support, not a claim about the fraction of actual fixed points.

One can read exact screening counts from the character sum. If W(z)=Σ_(d=0)^(b−1) z^(v_d) in the quotient z^q=1, the polynomial of residues for k-digit words is (W−1)W^(k−1), where subtracting 1 removes the leading-zero choice. Equivalently average its values at the q-th roots of unity. The nontrivial characters of the quotient subgroup are precisely the readings that can reject any words; characters annihilating the subgroup are identically blind. This zero-mode formula gives a filter. It cannot replace the integer equality D=0.

## One more modulus detects the lost position

Modulo b+1 the defect is Σ(d_i^k−(−1)^i d_i). Swapping unequal digits x,y between opposite-parity places preserves every histogram reading and the entire b−1 defect, but changes the b+1 defect by ±2(x−y). In particular, swapping 0 and 1 between positions 0 and 1 at length at least three keeps a fixed nonzero leading digit and always changes that reading. For the two words 101 and 110, the power-sum is 2 in every base; the b−1 defect is the same, the b+1 defects differ by 2, and neither word is a fixed point. This is exactly where an exchangeable digit histogram stops being a positional certificate.

For the twin triangle deficit, the transferable move is to **identify the blind characters before pooling**, and then retain a read that still distinguishes the named order or offset. The [positive-lag twin-pool theorem](https://github.com/eliottcassidy2000/math/blob/0dd84f8f342402fa89d39e96ef4e84198eb74300/research/hardy-littlewood-positive-block-pools-parity-rigidity-and-sharp-noise.md) is a direct example: after dividing lags by their gcd, all-odd lags hide reciprocal alternation, while a mixed-parity pool detects it. The [dyadic pair–pair energy](https://github.com/eliottcassidy2000/math/blob/6c902b97fe202317c1b689c0856c824a97e890bb/research/hardy-littlewood-dyadic-critical-pair-pair-energy.md) makes another choice: keep the within-block phases rather than only the total. These are exact independent detection theorems, not a theorem transferring digit fixed points to primes. As for the Armstrong wheel, the local filter leaves a separate global task: cancellation for the marked prime statistic.

### Two arithmetic contrasts from the counts

* **88 is a coincidence of totals with an informative contrast in mechanisms.** It counts base-10 positive fixed points, and also 7-vertex self-converse tournament classes, as the cited radix archive computes. The former changes under a base change; the latter survives recoding and comes from twisted Burnside, not from a digit equation.
* **58, 59, 62 and 103 are different types of numbers here.** The base-9/base-8 totals 58 and 62 straddle 60; 59 and 103 are prime and count the base-7 and base-14 catalogs. The [archived near-100 toothpick calculation](https://github.com/eliottcassidy2000/math/blob/6bea75d9c3cb7b9354aafe9d642a1556e4a5a489/research/k4-toothpick-chan-pak-and-signed-partner-read.md) exhibits 103 as a Hamilton-path count at star set {3,5,6,9}; that prime-valued count has a different carrier. The factorization table marks all 15 values without reinterpreting gaps between counts as prime gaps.

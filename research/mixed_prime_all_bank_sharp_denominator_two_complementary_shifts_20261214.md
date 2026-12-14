# Two complementary shifts attain the sharp denominator in every sheet bank

Let S be any bank of t≥2 distinct sheet primes. Split S into two nonempty sets U,V and put a=∏U, b=∏V. Then a legal signed discrepancy has exact minimum normalized degree
```
a + b + 1 − 1/2^(t−1).
```
In particular the general upper bound 2^(t−1) for the reduced denominator is attained by *every* bank with t≥2, with only three checkerboard terms. This extends [Euler's three-axis quarter witness and denominator bound](https://github.com/eliottcassidy2000/math/blob/e1642a6dd7aba3a68e06b068203989611121a0fd/research/mixed_prime_quarter_cost_three_axis_trade_20261214.md). It does not assert this is the first degree with that denominator.

## Construction and exact count

Use the prime-free block 1 and the unit checkerboard B on levels 0,1. Let T_W shift by one on each axis in W and multiply the weights by the product of those primes. Use
```
A = −B + (−1)^|U| T_U B + (−1)^|V| T_V B.
```
Each term is a legal zero-line signed array: every shifted prime divides the new high coefficients. Strip the parity sign (−1)^(sum of site coordinates) from the entries. The base cube then contributes −1, the U-shift cube a, and the V-shift cube b. The shifted cubes meet the base in faces of sizes 2^|V| and 2^|U| respectively. They meet each other only at the all-one site, which belongs to both faces. Since a,b>1, the raw l1 mass is
```
2^t(1+a+b) − 2(2^|U|+2^|V|−1).
```

The [sitewise maximum prefix norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md) can exceed the absolute weight only at a middle site of a line with more than one adjacent alternating pair. For an axis in U, two types of alternating pairs can contribute along that line: an end-0 pair in levels 0,1 from the base and V-shift cubes, and an end-2 pair in levels 1,2 from the U-shift cube. When both pairs are present, the other U coordinates are all 1 and all V coordinates belong to {0,1}. After the parity sign is stripped, the pair magnitudes with their signs are:
- end-0: −1 if the V coordinates are not all 1, or b−1 if they are all 1;
- end-2: a.

At level 1 the competing prefix budget for that axis equals the sum of the two absolute magnitudes; the absolute weight equals the absolute value of their sum. The raw padding is therefore 2 at the middle site if the V coordinates are not all 1, and 0 otherwise. Lines with only one alternating pair pay no extra. Consequently every U direction selects the *same* 2^|V|−1 extra sites (U all 1, V binary not all 1). The V directions similarly select the disjoint 2^|U|−1 sites. Taking the maximum before summing adds exactly
```
2(2^|U|+2^|V|−2)
```
to the raw l1 mass. The total is 2^t(1+a+b)−2, divided by 2^t for normalized degree. At every site any competing axis budget has the same parity as its signed entry, and the sum of entries vanishes, so a normalized denominator larger than 2^(t−1) is impossible.

## Balancing the prime products

Within this family the cheapest choice is the partition with products closest to sqrt(∏S) on the logarithmic scale, equivalently minimizing their sum at fixed product. For {2,3,5,7}, use 2·7=14 and 3·5=15, giving 239/8. For {2,3,5,7,11,13,17}, the products 714 and 715 are consecutive, giving 91519/64. The three-sheet formula with products pq and r gives pq+r+3/4 for any triple p<q<r; (2,3,5) is Euler's 47/4 example. For two sheets it recovers the [true first defect](https://github.com/eliottcassidy2000/math/blob/681b107ecb2343904049cc3d48970b3c49cabc58/research/mixed_prime_all_two_sheet_first_fraction_20261214.md).

[Replay](./mixed_prime_all_bank_sharp_denominator_replay_20261214.js): 260 bipartitions across ten banks of two through eight sheets, comparing the closed formula to literal coordinate-prefix pricing. This concerns cycle-trade realization costs, not the fixed-order Erdős #600 gap.

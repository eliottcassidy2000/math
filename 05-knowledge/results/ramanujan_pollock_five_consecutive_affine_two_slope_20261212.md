# Five consecutive Pollock targets on a cubic family

For every integer m≥24 the five consecutive numbers centered at

    C(m) = (19m³ + 1679m)/6

are each sums of five distinct positive tetrahedral numbers. With shifted indices T(x)=(x³−x)/6, apply slopes (1,1,1,2,2) to the five columns of this offset table:

| Target | offsets |
|---|---|
| C(m)−2 | -9, -8, 1, -8, 12 |
| C(m)−1 | -10, -9, 11, -7, 9 |
| C(m) | -9, 0, 9, -10, 10 |
| C(m)+1 | -11, 9, 10, -9, 7 |
| C(m)+2 | -1, 8, 9, -12, 8 |

The offsets in either slope class are distinct within each row. For m≥24 the first three indices are at most m+11, and the last two are at least 2m−12>m+11. All five indices are at least two, so their tetrahedral numbers are positive and distinct. Different rows can and do reuse indices.

## Exact coefficient test

For a slope list a, offset list z, and T as above, the coefficients of the common cubic are governed by the two weighted moments Σaᵢ²zᵢ and Σaᵢzᵢ², not by the ordinary first and second moments of the offsets. In every row of the table,

    Σaᵢ³ = 19,  Σaᵢ = 7,
    Σaᵢ²zᵢ = 0,  Σaᵢzᵢ² = 562,
    ΣT(zᵢ) = −2, −1, 0, 1, or 2 in row order.

Expand ΣT(aᵢm+zᵢ): the numerator is 19m³+(3·562−7)m plus six times the displayed constant. This proves the identity at every integer parameter; checked all 2445 row/parameter combinations for 24≤m≤512 independently with exact integer arithmetic. The centers increase strictly, with successive gaps above five, so the displayed family has (6X/19)^(1/3)+O(1) distinct five-run centers at most X.

This does not contradict [the sharp fixed-moment three-run ceiling](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/cauchy_pollock_fixed_moment_three_consecutive_sharp_20261211.md) or [Lagrange's fixed-moment span and energy result](https://github.com/eliottcassidy2000/math/blob/84f0d7ee7ff800a99f7f0795c6e7198e1aaef4cd/research/lagrange_pollock_three_run_unrestricted_span_and_energy_20261212.md): the actual first and second moments can change from row to row. Compared with [Cauchy's distinct 20-index polynomial four-runs](https://github.com/eliottcassidy2000/math/blob/d04e2df7303383763f10870c42d265967b770203/05-knowledge/results/cauchy_pollock_polynomial_four_consecutive_distinct_20261212.md), these five-runs have many more centers but only distinctness within a presentation. Neither result gives pointwise Pollock coverage.

The weighted-signature search found the displayed rows among offsets in [−12,12]. This is a certificate of existence, not a minimum-radius or maximum-run theorem.

## A second cubic family with all twenty indices distinct

For four globally disjoint representations, use slopes (1,1,2,3,3) and offset rows:
```text
-3  5  -11  -8  2
-10  6  4  -10  -2
-9  7  -10  -7  1
-8  0  5  -11  -1
```
The weighted moments are A=−96 and B=480; the cubic leading sum is 64 and the slope sum is 10. The four tetrahedral totals are
```text
(64m³−288m²+1430m)/6 − 287 + j,    j=0,1,2,3.
```
The offsets across all four rows are distinct within each shared slope class. When m≥24, the intervals for slopes 1, 2 and 3 are disjoint (the maximum difference between any two offsets is less than 24). All twenty indices are therefore globally distinct and positive. Replayed every parameter from 24 through 1024 with exact integer arithmetic. This also gives order X^(1/3) distinct centers up to X **with** the global disjointness condition, for four consecutive targets rather than five. It is still only a sparse family, not arbitrary-target coverage.

# The sharp two-panel dyadic exponent at every sufficiently large count

The [prime-count construction](https://github.com/eliottcassidy2000/math/blob/d7d53b8d77e28b95a35cb67b8a592ba4fcedbdc1/research/mondrian-two-24-panels-sharp-one-fifth-dyadic-exponent.md) actually gives
`d_N=N/5+o(N)` along **all** sufficiently large integers N, not just primes. Keep its two inner vertical-first arms of lengths q−2 and q+1, for a prime q near 2N/5, and their horizontal join of size m=2q−1. Keep its outer vertical-first spine. Only the rotated-collision proof changes.

## Outer strips police each other over the reals

In raw coordinates the joined m-piece rectangle has width 1, height m and unit tile area. Write W_j for the raw width when j tiles are present and r_j=W_j²/j. For odd j the next cut is vertical; its strip has raw width W_j/j. The subsequent horizontal cut, when present, contributes a strip of width W_j(j+1)/j. Set s_j=r_j(j+1)/j.

For odd j, direct multiplication gives
```
r_(j+2) / r_j = (j+1)^2/[j(j+2)] > 1,
s_(j+2) / s_j = (j+1)(j+3)/(j+2)^2 < 1.
```
If N is odd, the final forbidden raw product r_N lies strictly between r_j and s_j at every vertical cut j<N. If N is even, r_N=s_(N−1); it lies strictly between r_j and s_j at earlier vertical cuts, and equals s_j at the final cut j=N−1. For the vertical strip at j, the most recent preceding horizontal strip has raw width W_j (if there is one), and the first following horizontal strip has raw width W_j(j+1)/j (if there is one). Their products with the vertical width are r_j and s_j. Horizontal widths increase strictly, so no such product is r_N; the equality at the final even cut is against a *nonexistent* following strip. Vertical widths decrease from 1/m and horizontal widths are greater than 1. Their same-type products cannot equal r_N, since 1/m <= r_N <= (m+1)/m² < 1. This argument also tests a width against itself and so excludes square strips.

## A late prime protects all inherited rectangles

Take a prime P with m<P<N and N<2P. Such a P exists for all sufficiently large N by the prime number theorem, e.g. in (0.85N,0.95N) once q/N is close to 2/5. P is odd, so the outer spine makes a vertical cut from P to P+1. In normalized widths this changes every old width by the common factor P/(P+1), and appends 1/(P+1). Before that cut every width is a P-unit: the panel data have no such prime in their numerators or denominators for sufficiently large P, and all earlier cut indices are less than P. Afterward every old width has P-valuation 1; every new width has valuation zero, since no later index is a multiple of P. The target product 1/N has valuation zero, so a rotated collision could only involve two strips born at or after the P→P+1 cut. The real inequality already ruled those out. All ordinary width equalities remain excluded by the original q-adic seam plus the real separation of outer widths.

The integer side valuation is still
`max(N−2q+1,3q−N)+O(log N)`. Even N changes the height charge by at most v₂(N), already within the error. The lower bound from the [dyadic cost paper](https://github.com/eliottcassidy2000/math/blob/fd2b23a4a3dd2aba980d795a3117204e7cb869a6/research/mondrian-two-panel-dyadic-clearing-cost.md) now matches the leading constant for every large N. No conclusion about the least odd part or other grammars is needed.

This is a mixed certificate of the kind used in the prior marked-width work: the q-mark excludes equality across the inner seam, the P-mark reduces the inverse-width test to a tail, and real order decides that tail. The last strip illustrates why keeping a boundary mark matters: the only endpoint equality is with a rectangle not in the partition.

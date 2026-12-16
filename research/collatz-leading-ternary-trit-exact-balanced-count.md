# Exact bounded discrepancy of the leading ternary trit on a nonperiodic signed Collatz orbit

This sharpens the [ternary rotation and return-lag test](https://github.com/eliottcassidy2000/math/blob/d8a44dddb4fb657a3fb23226c93aec4a016515a4/research/collatz-signed-return-bohr-test-and-ternary-mantissa.md). The first ternary digit is not merely equidistributed with the Benford frequencies: its **counting discrepancy in any block is bounded**, independently of the block length or start. In fact the finite identity below works for every signed shortcut segment, periodic or not.

For a positive integer magnitude n define E(n)=floor(log_3 n) and b(n)=1 if its leading ternary trit is 1, and 0 if it is 2. On either signed shortcut rail,
```
E(T_s(n))−E(n) = 1_(n odd) − b(n).
```
For n even, halving either stays in the current ternary scale or drops exactly one, separated by n=2·3^E. For n odd compare (3n+s)/2 with 3^(E+1). The threshold at the source is 2·3^E, an even integer. The nearest odd integers on its two sides, 2·3^E−1 and 2·3^E+1, map respectively below and above 3^(E+1) for **both** s=±1. The other scale boundaries cannot be crossed by the half-unit correction either: at the lower bound n=3^E the target is at least 3^E, and at the top the target is below 3^(E+2). So the identity has no exceptional carry sites.

On a segment from time t of length N put P_j=2^j n_j/3^o_j (normalized mass) and alpha=log_3 2. Telescoping the first identity and substituting the exact logarithm gives
```
sum_(j=t..t+N−1) b(n_j) − alpha N
 = frac(log_3 n_(t+N)) − frac(log_3 n_t) − log_3(P_(t+N)/P_t).
```
Thus its absolute value is at most 1+|log_3(P_(t+N)/P_t)|, and in each direction the signed monotonicity of P improves one side of the error.

For a nonperiodic orbit the range is injective, so [orbit capacity](https://github.com/eliottcassidy2000/math/blob/f424d5cdf976e4ae06a9d949f4a7812c0aaeab7d/research/collatz-recursive-occupancy-entropy-threshold.md) implies a uniform bound on the sum of reciprocal odd magnitudes, by dyadic summation. Along either rail the normalized mass changes on odd steps by factors 1+s/(3n), so its logarithmic variation is uniformly bounded. This gives a universal finite discrepancy constant for all nonperiodic starting magnitudes. More sharply, if m_t=min_{j>=t} n_j, the discrepancy of every block after time t is at most
```
1 + O(m_t^(theta−1)/sqrt(log(2m_t))),   theta=H₂(alpha),
```
using the same reciprocal tail. Hence at late times every block is nearly as balanced as a mechanical rotation word, without claiming its named bits eventually coincide with one fixed rotation code.

A periodic orbit has rational leading-trit frequency, so its discrepancy from alpha grows linearly. This gives a dichotomy in infinite orbit records, not a finite certificate or a proof of periodicity. The bound is independent of how many odd positions the block contains. It is stronger for first-trit counts than applying ordinary interval discrepancy to an approximate ternary rotation, and rests on the exact placement of the even threshold between adjacent odd source integers.

Archive transfers: [ordered pooled boundary reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ordered-pooled-boundaries-and-weighted-cycle-localization.md) treat endpoints as the surviving part of a sum; [signed diagonal charts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fermat-bott-clock/signed-diagonals-and-collatz-rails.md) retain the sign at the boundary; [the Fermat valuation bank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-phase-quotient/two-tight-traces-integer-saturation.md) suggests using the integer threshold rather than a generic continuity estimate.

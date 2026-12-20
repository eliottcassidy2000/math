# The saturated (one seven, two eights, six nines) 26-lane profile is impossible

The unrestricted optimum for five whole-lane erasures is still **26 or 27**. The [QR maximum-weight incidence argument](https://github.com/eliottcassidy2000/math/blob/a1aa17ebc5cb826f8f7489f007ee1a61ffad8cdf/research/elliptic-five-erasure-26-qr-maximum-weight-incidence.md) reduces the profile with one named weight-seven row, two eights and six nines to a single column histogram: four pair columns, nineteen triples and three quadruples. The histogram itself cannot carry the named seven-row.

For clarity, take the eight intersections with the other named rows, counting each common column once per other row. Each intersection is at most one: otherwise the weight-seven row leaves at most five sites outside the other named support, failing the distance-six projection condition. Hence their sum is at most eight. But a seven-row occupying seven columns of degrees at least two has a baseline of seven such incidences. Every occupied degree-three-or-higher column costs at least one more. That row must therefore occupy **at least six pair columns**, whereas the whole histogram has only four. Contradiction.

This is the marked-row version of the [other mixed-profile low-degree cut](https://github.com/eliottcassidy2000/math/blob/25c99a6b19293b94ac9c92221380a5dce01b789e/research/euler-elliptic-five-erasure-two-mixed-26-profiles-excluded.md). In general a weight-seven row with s occupied singleton columns needs at least 6−2s pair columns. For a such rows, if the board has h₁ singletons and h₂ pairs, the necessary condition strengthens to
```
6a − 2h₁ ≤ h₂ + min(h₂, binom(a,2)).
```
A pair column counts twice toward the demand only if both ends are seven-rows, and each such pair of named rows can share at most one site. This cut is independent of the quadratic form comparison. It eliminates this profile, not all 26-lane banks, and is not a finite BSD rank test.

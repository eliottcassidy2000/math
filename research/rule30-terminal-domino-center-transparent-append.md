# A terminal domino also preserves the single-seed Rule 30 trace

The [transparent spaced append](https://github.com/eliottcassidy2000/math/blob/da963c50ab693716a7a5245ae8bba849ff60643d/research/rule30-exact-half-distance-tape-and-center-transparent-seed-extension.md) adds a cell two sites beyond a right endpoint. A terminal adjacent cell also works, under a different exact local guard. Suppose a finite seed has rightmost live site a and both sites a−1 and a−2 zero. Then appending a cell at a+1 leaves every stationary column at or left of a unchanged for all time. Their row discrepancy has size one at even times and two at odd times.

Use the right-edge frame with origin a+1+t. For the five-site register with indices −4 through 0, encoded with the least index as the low bit, the update is T(z)=z XOR ((z>>1) OR (z>>2)). The two initial registers are 8 and 24 because the two guard sites are zero. Their exact returns are
```
8  → 14 → 9  → 15 → 8
24 → 22 → 25 → 23 → 24 .
```
Thus the difference is 16 at even times and 24 at odd times, occupying relative site 0 or sites −1,0 respectively. The five-site restriction is closed on its right. Moreover a discrepancy at −1 or 0 can feed only sites ≥−3 in one step, so no discrepancies can escape to the left of the register. In stationary coordinates the discrepancy is at a+1+t (even t) or a+t,a+1+t (odd t); this proves the claim, including t=0. Unlike the usual spaced append, this guard cannot simply be reused at the new endpoint.

For the seed just at 0 the guard holds. Thus {0,1} realizes the same center as {0}. The spaced-append theorem independently gives the seeds {0,2,…,2k} (whose trailing guard in general is different). An exhaustive scan among seeds of width at most 11 with leftmost site fixed at 0 and through times 0,...,159 found precisely these two families of candidates; that finite scan does not certify the adjacent-at-the-far-end family indefinitely.

This is a second exact change of seed for the same prize trace, which does not prove balance, nonperiodicity, or a running-time bound. The four-state phase register is part of the comparison, not a clock for the stationary center.

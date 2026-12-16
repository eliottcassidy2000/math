# Surviving Collatz addresses must escape narrow strips often

Use the [sharp normalized carry envelope](https://github.com/eliottcassidy2000/math/blob/f2445d50c8b2b1bd941048a47b325ad17657e4e7/research/collatz-signed-odd-table-gluing-and-sharp-first-crossing-carry.md) and [the odd-run endpoint surplus floor](https://github.com/eliottcassidy2000/math/blob/1a33a91a01e8c8849ea703980ba9b4fc9bec0198/research/collatz-mechanical-address-not-positive-and-surplus-floor.md). On the plus shortcut rail suppose the coefficient surplus X_j=o_j−alpha j is nonnegative for every j, where alpha=log(2)/log(3). Then for every fixed nonnegative w,
```
limsup_(J→∞) #{j<=J : X_j<=w}/J <= min(1, 3^w/(6 log 3)).
```
In particular **at least 1−1/(2 ln 3)>54% of prefixes, in lower asymptotic density, have surplus greater than one**. This statement does not assume bounded surplus.

Indeed the orbit cannot repeat: the affine return of a positive point with positive carry requires multiplier strictly less than one, and repeating that return forces the prefix surplus eventually below zero. On a prefix in the low strip, o_j<=alpha j+w. The sharp normalized carry bounds its height by [3^w/(6 log 3)+o(1)]j. Thus all these distinct heights through depth J fit among the first [3^w/(6 log 3)+o(1)]J positive integers. The comparison deliberately ignores heights on the high prefixes, so no finite cap on the rest of the orbit is needed.

## Stronger bounded-strip capacity: do not count two even endpoints in one tower

For bounded-surplus candidates, the prior proof charges adjacent odd steps to the distinct even states y ending their odd runs, with per-state charge at most max(0,v_3(y+1)−1). An additional overlap is **real**, not a discarded residue: after y, the even run reaches its odd part z. Distinct ending states must have distinct odd parts z, or the trajectory repeats. We may use at most one y=2^b z per odd core.

For any r>=2, the number of possible distinct odd cores that have some y<=M, v_3(y+1)>=r is
```
M/(2·3^r) · (1−2^(−ord_(3^r)(2))) + O(log M).
```
To see this, for each b>=1 the odd core is in a single residue class mod 2·3^r and satisfies z<=M/2^b. The classes repeat with the order of 2; within one class the least positive b has the largest allowed interval and dominates every later occurrence. Distinct classes are disjoint, so summing the geometric lengths over one period gives the formula. Only b<=log_2 M need be enumerated, and extending the geometric tail contributes a bounded error. The order is 2·3^(r−1): v_3(2²−1)=1 and cubing increases the valuation by one.

Hence the total available weighted charge in distinct odd cores is asymptotically at most C M+O((log M)^2), where
```
C = sum_(r>=2) (1−2^(-2·3^(r−1)))/(2·3^r).
```
This is a nested-residue upper bound, not a claim that every weighted slot can simultaneously be used by an orbit. It is strictly smaller than 1/12 (the r=2 term alone saves 1/1152). Comparing (2alpha−1)J required charges with the old height envelope yields the improved floor
```
limsup X_j >= log_3(6 log(4/3)/C).
```
The constant improves only slightly; the gain of this read is distinguishing the repeated dyadic towers rather than paying for them independently. Neither result forces all integer addresses across the coefficient threshold.

Archive routes: [signed-table odd clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/signed-collatz-odd-conjugacy-midpoint-and-tower.md) motivate recording the odd core, [common endpoint gates](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/collatz-common-endpoint-gates-and-rule90-overlaps.md) motivate charging only actual meetings, and [finite reserve capacity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/joint-wedge-capacity-signed-forest-circulation.md) motivates isolating the low-strip states while leaving the other heights unrestricted.

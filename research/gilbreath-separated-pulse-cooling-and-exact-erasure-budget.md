# Separated-pulse cooling and the exact cost of defeating its certificate

For a d-column absolute-difference cascade with arbitrary initial entries in [0,H] and binary drive, a sufficient **arbitrary-placement** pulse budget is d(H−1) ones. This improves the [stage-by-stage stencil budget](https://github.com/eliottcassidy2000/abstract-structures/blob/e0c3b85289fe8287095b6c5686a0ab7967e89c7f/concepts/exact-vs-noisy-traces/gilbreath-five-hot-noisy-drive-sharp-reset.md) when d is large. The bound is sharp for every power-of-two width and every H, and for H=2 at every width.

More precisely, choose any H−1 input ones at t_1,...,t_(H−1) with t_1>=d and t_(i+1)−t_i>=d (steps start at 1). Those marked positions alone certify cooling, independent of all other binary letters. This gives a certificate with a sharp erasure audit, stated below. Exact certificate robustness is not necessarily exact physical robustness.

## A moving boundary for the maximum

Suppose height h>=2 survives at time t, with all initial entries <=h and every drive letter <h. Trace it backward through its unique height-h parent: a gate outputs h exactly when its parents are h and 0. In forward order the tracked column can stay put across a time step or increase by crossing consecutive horizontal gates. Denote its selected column at the end of each row by J_t. Old entries from J_(t−1) up to J_t belong to {0,h}: the first is h and later ones on the crossed segment are zero. New entries along the same segment are h. This is the [maximum corridor used in the opposite-boundary proof](https://github.com/eliottcassidy2000/math/blob/73e333dfe59b7d69af69f7e95e91a308bcc6aaed/research/fermat-gilbreath-whole-rectangle-height-cooling-opposite-boundary.md), here phrased as a rightmost-interior-site clock.

Read backward across a row from J_(t−1). Whenever old and new entries are both in {0,h}, the new entry immediately to their left is in {0,h}. When the old entry is strictly interior and the new entry at that position is an endpoint value, the new entry one step to its left is strictly interior (it is either the old entry or its complement to h). Consequently the **rightmost strictly interior site to the left of the traced maximum shifts exactly one place left per step**, until it exits column zero. If none exists it stays absent. Thus any positive drive letter at time at least d makes a surviving maximum impossible, as its column-zero value is strictly interior. Applying this from each preceding cut proves the separated-pulse criterion. Counting d new ones instead of d new positions supplies each next cut, so d(H−1) arbitrary ones suffice. Gaps between ones can only help this argument.

For sharpness at dyadic widths use the [constant-one one-hot witness](https://github.com/eliottcassidy2000/abstract-structures/blob/efb6befe571fff338c5fef84effe639c76fd4e75/research/gilbreath-all-one-drive-sharp-dyadic-multilevel-cooling.md), which first cools after d(H−1) consecutive ones. At H=2 and any width, put a single 2 in the last column. Prescribe zero at the previous column for d−1 steps under constant-one input. The prefix initializes uniquely: if r=d−1 and its outgoing bit is held at zero, backward substitution per row sends binary a to (Ja)_i=sum_(l>i) a_l for i=0,...,r. The first r driven values (J^t a)_0, 1<=t<=r, are an invertible triangular test on a_1,...,a_r, since the coefficient of a_t is one and lower indices are absent. All are set to one, so the last column stays 2 for d−1 pulses; the universal bound finishes at pulse d.

## Exact robustness of the separated-pulse certificate

Discard observed ones before step d (none can be chosen for the initial cut). Let p_1<...<p_m be the remaining observed one positions. In the nontrivial case H>=2, r=H−2. The minimum number of reported-one deletions that break this certificate is exactly
```
m - max number of p_i covered by r intervals of diameter d−1.
```
Indeed the greedy earliest available p gives a maximum d-separated packing and simultaneously defines a cover by windows [p,p+d−1]. Thus a subset with no H−1 separated pulses is precisely one coverable by r such windows. A drive substitution 0->1 cannot hurt this particular certificate; the worst adversary uses only 1->0. Hence the formula is also the exact minimum number of arbitrary bit substitutions that defeats it. If the formula is zero the reported drive already fails this test. If it is e+1 or larger the test is valid against up to e wrong reports.

For an exact replay, set next(i) to the first index with p_next>=p_i+d (or m+1), and C(0,i)=0, C(r,m+1)=0. Then
```
C(r,i) = max(C(r,i+1), next(i)−i + C(r−1,next(i))).
```
If i is covered, start the first window there, extending it right without loss and shifting any overlap of the next interval to its uncovered suffix. Otherwise skip i. Two pointers give the next table in O(m), and the recurrence uses O(Hm) time and O(m) working storage. This prices the max-corridor proof's receipts, not the exact state-enumeration decoder for a given small cascade or the existence of a sufficiently long actual prime collar.

## Small exact physical budgets (not only a certificate)

For a finite cap box the true sharp ones budget can be found separately by a directed graph: vertices are hot states, arcs are the surviving 0/1 updates, weighted by the drive bit. Relax from all hot states with value zero. No cycle has positive weight, by the d(H−1) bound. The largest reached weight plus one is the true budget. A replay confirms sharp cap-two budgets d for d through 11 and gives, for d=1,...,8 at H=3, the respective budgets 2,4,5,8,8,10,11,16. The dyadic entries match the theorem; non-dyadic improvements for H>2 are not classified here.

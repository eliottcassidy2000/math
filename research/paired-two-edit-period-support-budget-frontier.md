# Exact support-budget frontier for the large paired two-edit periods

[Shannon’s period maximum](https://github.com/eliottcassidy2000/abstract-structures/blob/b0887f9e83e8946f70f31641c5b7edc0c9b0fb64/abstract-concepts/two-edit-paired-verifier-exact-largest-period.md) gives the sharp g=G(P) on P probes. [Euler’s extremal support price](https://github.com/eliottcassidy2000/math/blob/1b29667c78d738de188de70668b7cd777c485cc3/research/two-edit-largest-period-exact-support-cost.md) gives 2P−2 distinct supports at that point. The whole **large-period regime** has an exact support frontier once we allow two-slot pins, which are ordinary paired two-edit comparisons.

Include the base shores and give a budget of 2+2e distinct supports (e nonbase complementary pairs). Put
```
M = min(P, 2e−P+4).
```
If M≥32 and G(M)≥P, the largest attainable period is exactly **G(M)**. More generally in that range of M every period is at most max(P,G(M)). In particular this inserts Shannon’s exact mod-4 correction, not just the leading quadratic term, into this part of the support-budget frontier.

## Upper bound: choose two imbalanced components

At slope two with paired supports, contract equality components of the cross-shore exchanges and discard every component touched by a pin. If there is a surviving balanced component, its own constant integer layer gives an exact level at most P. Similarly, if a surviving singleton lies on one shore and a component has opposite imbalance, the singleton can balance one copy of that component, with exact level at most P. Without an opposite imbalance, a surviving singleton cannot be used in a positive exact level; any positive exact level then requires a balanced component, again giving the earlier bound. Thus any period exceeding P has no surviving singletons or balanced components and has a pair of surviving components with opposite imbalances.

Pick such a pair and let L be their total size. They need at least L−2 distinct cross-shore equality relations. These paired reports touch no probe outside the two components. Every other probe must be touched by some leftover nonbase pair: an untouched probe would be an unpinned singleton. A nonbase pair can touch at most two probes. Therefore
```
e ≥ L−2 + ceil((P−L)/2),     L≤M.
```
The two selected components by themselves give a positive exact level whose primitive value is their two-component period. The original period divides that value. Place their exact two-component bank on M probes by adding only forced-zero slots (no support budget is being asserted for this comparison bank). By definition the two-component period is at most G(M). Distinct complementary pairs can be counted by their near-shore representative here since P≥32 and the two bases differ in P positions.

## Attainment

Use Shannon’s two-star extremizer on M probes. Its exchange budget is M−2 pairs. Pin the other P−M probes, all placed on one shore, using two-slot pins and their complements. A two-slot deletion at exact cost forces both weights to zero. The pair count is M−2+ceil((P−M)/2)≤e, and the exact-level monoid is unchanged. If M<P then P−M is even and this uses the entire allotted budget. This proves sharpness whenever G(M)≥P; below that large regime, surviving singletons or balanced components may compete and the general upper bound need not identify the optimum.

For budgets e≈cP with 1/2<c≤1, the sharp leading term becomes (2c−1)^2 P²/4. The missing probe budget is paid *twice* in active component size: each lost active equality relation still leaves slots to account for, but one paired two-slot pin covers two. This is specifically about largest least period under paired two-edit support budgets, not transient size or a statement about unpaired Rule 30 offsets.

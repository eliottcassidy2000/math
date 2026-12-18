# The exact price of rotating the Petersen pair addresses

Keep the six flags, only append pair XORs, and require the check multiset to rotate with the five rim sites (the balance flag is fixed). In the [unrestricted pair-only model](./littlewood-petersen-pair-only-all-distance-cut-frontier.md) the two-site cut must have size at least t=D−2. Under rotation, the exact added budget for t=8h+r is

|r|0|1|2|3|4|5|6|7|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|rotation-invariant budget minus 15h|0|5|5|10|10|15|15|15|
|unrestricted budget minus 15h|0|4|5|7|8|11|12|14|

Thus the worst rotation premium is four reports, always at residue five; the premium does not grow with the error budget. Contrast with [the fair quadratic and Paley ladder](./project-zeros-petersen-pinned-paley-fair-distance-ladders.md): these are mild pair checks (4–6 split), not arbitrary fair checks, and physical addresses rather than marginal split are constrained.

## Three orbit counts

The complete graph on six addresses decomposes into three five-edge orbits: rim cycle, rim star, and hub spokes. Let their multiplicities be x,y,z and s=x+y+z. The three types of two-cut (adjacent rim, nonadjacent rim, and hub–rim) have size 2s+2y, 2s+2x, 2s+2z respectively. A minimum cut of at least t therefore exists at width 5s iff 2(s+floor(s/3))≥t, attained by balancing orbit multiplicities. The formula inverts this one-dimensional inequality. The same proof applies if reflections are required, since they preserve the three orbits. If instead every relabeling is required, only uniform K6 copies are possible, with budget 15 ceil(t/8).

## Eventual exact periodicity for every address symmetry

In fact the required pair-only width W_H(t) for **any** fixed subgroup H of S6 satisfies W_H(t)=15+W_H(t−8) for t≥113. Adding one copy of K6 always proves the upper inequality. For the converse use an optimum, let s_ij be its nonnegative two-cut excess over t and σ_i its row sums. Write E=Σ s_ij=8W−15t. Inverting the pair-cut equations gives

`m_ij = (t−E)/8 + (σ_i+σ_j−2s_ij)/4 ≥ (t−E)/8.`

When t is divisible by eight, uniform copies are already optimal by the sum bound. Otherwise E≤120−15r≤105 by rounding up to uniform copies. At t≥113 every edge therefore has a copy to remove, including in a symmetric optimum. Removing the entire K6 preserves H and subtracts exactly eight from each required two-cut. This proves the recurrence; it does not assert an optimal fivefold or fully symmetric shtuka lift.

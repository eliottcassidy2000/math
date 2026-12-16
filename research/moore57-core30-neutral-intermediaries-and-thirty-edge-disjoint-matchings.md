# The split Moore-57 core forces thirty edge-disjoint neutral matchings

**Conditional.** Assume a 397-coclique in a degree-57 Moore edge grid, with 30 negative cells and no head-bank excess. [Ramanujan's coordinate count](https://github.com/eliottcassidy2000/math/blob/82cd5f47bd84fb25e2a8a1b754d9a416caebbaa9/research/ramanujan_moore57_core30_no_sign_crossings.md) excludes every positive-negative edge in this profile. This supersedes the more limited [five-hole cut-wing veto](https://github.com/eliottcassidy2000/math/blob/a37be589adf34a529277aaebdfaefb6066a307f6/research/moore57-five-hole-wing-crossings-residual-commutator.md). We use the exact gap between a missing route count and a named realization, as in the [Gilbreath trusted-prefix tariff](https://github.com/eliottcassidy2000/math/blob/eb76b7071f3372b3fdb74303b3d88aa44579c15d/research/gilbreath-marked-pooling-trusted-prefix-digit-budget.md) and the [octavic two-prime address conflict](https://github.com/eliottcassidy2000/math/blob/50021c485c6f8bfaa67616d6bd3bd17fb5ae6a12/research/octavic-fixed-field-return-real-and-local-distribution.md). These are methodological parallels, not imported graph theorems.

Let N be the negative core. Write t for the number of dirty coordinates, h for the number of holes in the clean square, l(v) for the number of other negatives on dirty lines through v, and L for the sum of l. Each of the ten clean lines carries exactly five negatives. The number of negative neighbors of v in N is 4+t(v), and its remaining 51−t(v) grid neighbors are neutral. The positive support consists of a weight-two root z, 15 weight-one parents, and 90 weight-one leaves. Write P* for those 105 weight-one sites. Each parent has its six leaves and z as positive neighbors, and each leaf has its parent and seven other leaves. All positive sites are doubly dirty. Each v in N has a distinct named, doubly dirty neutral bridge to z, and that bridge is adjacent to one negative and no weight-one positives.

## Per-negative ledger

For v in N let q(v) count negative targets that differ from v in both coordinates but have no one- or two-step route to v inside N. Define e(v) to count the clean-coordinate incidences of the neutral grid neighbors of v (one neutral vertex can cost two). There is one grid neighbor of v in each other row and each other column, so the total clean-coordinate capacity at v is 8+t(v). The negative neighbors consume 2(4+t(v))−sum_{u~v,u∈N}t(u). Therefore
```
e(v) = sum_{u~v,u∈N} t(u) − t(v).
```
For the route count, there are 29 other negative sites, of which exactly 4(2−t(v))+l(v) are excluded by coordinate coincidence. Distinct internal one- and two-step routes consume exactly sum_{u~v,u∈N}(4+t(u)) eligible targets. Consequently
```
q(v) + e(v) + l(v) = 5 − t(v).
```
Every missing target is reached through a unique neutral intermediary in the grid. Indeed, different coordinates exclude both heads and an adjacent pair would not be missing. The middle vertex cannot be positive by zero sign crossings or negative by the definition of q. With n(y) the number of negatives adjacent to a neutral y, this says
```
q(v) = sum_{neutral y~v} (n(y) − 1).
```
Thus among the 51−t(v) neutral neighbors, at most q(v) have another negative neighbor, and at most e(v) touch any clean line. At least 46+l(v) are doubly dirty with v as their only negative neighbor. One is the z bridge. At any other such y the exact grid defect equation says “positive neighbor weight minus one equals one,” so it neighbors exactly two distinct sites of P*.

## A matching per negative, on one shared 105-site palette

Join the two positive neighbors of each such nonbridge neutral y by a marked edge on P*, colored by its unique negative neighbor v. Within one color, these edges form a matching: if two witnesses shared a positive endpoint, v and that endpoint would have two distinct common neighbors. Across colors no edge repeats because its two positive endpoints would have two common neighbors. Each color has at least 45+l(v) edges, so there are at least 1350+L distinct marked edges. In particular each individual negative must reach at least 90 of the 105 ordinary positives through its doubly dirty, single-negative paired witnesses.

The host graph for these matchings is known from the positive footprint and its internal adjacency alone: use pairs on different rows and columns which are neither adjacent nor at positive-induced distance two. Its exact degree at a site p of P* is 42−l_P(p), where l_P(p) counts other members of P* on its row or column. To check 42 before deleting same-line pairs, a parent has six other ordinary positives at distance one and 14+6·7 at distance two. A leaf has eight at distance one and 5+7·7 at distance two (exclude z). Both counts give 42 of the other 104 left. Girth makes the listed endpoints distinct. Same-line pairs are disjoint from those already removed because their common head is outside the positive grid.

This gives a concrete next search: the marks must realize thirty disjoint matchings in this host graph, not just the right total number of pairs. Each color must also avoid any ordinary positive on either line through its negative v. With partial neutral adjacency data the color's witness candidates can be deleted further. No feasibility or nonexistence claim is made for the resulting simultaneous matching problem.

## Global checks

The site types give sum t=10 and sum t²=20−2h. Counting incidences yields
```
sum_y n(y) = 1520
sum_y (2−t(y)) n(y) = sum_v e(v) = 50−2h
sum_y binom(n(y),2) = (sum_v q(v))/2 = 45+h−L/2.
```
For the middle equality, sum the neighbor incidence formula to get sum_v t(v)(3+t(v)). For the last equality use the per-site ledger, then count each missing pair once at its unique neutral witness. These checks explain why collisions cannot be concentrated arbitrarily near one negative cell.

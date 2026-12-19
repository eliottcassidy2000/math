# Arbitrarily many covariance sign reversals with one common reward on a cycle

Take a bare odd cycle of length 2d+1 with d≥3, and two named pages (edges) at circular distance d. Every vertex independently chooses one of its two incident pages, with probabilities fixed before tilting. Tilt by the same reward z>1 for every mutual page. The **maximum number of sign changes of the covariance of the two names is exactly d−1**. The vertex biases are needed for this construction, but do not vary with z. Thus the one-reversal and two-reversal examples do not bound a single common reward as spine size grows.

## Polynomial upper bound

Use the [exact named-page switching identity](https://github.com/eliottcassidy2000/abstract-structures/blob/865cf0ac54beabf543647d90b039953402775f67/research/moonshine-named-page-covariance-exact-alternating-components.md), a weighted form of the [independence-polynomial Christoffel–Darboux mechanism](https://arxiv.org/abs/1409.2527). Let x_i=t λ_i with t=z−1. The line graph is the same odd cycle. Each witness is a contiguous proper interval of s vertices containing the two names, and contributes its signed product of activities times the square of the independence polynomial of the complement of its closed neighborhood. The complement path has max(0,n−s−2) vertices. Hence every term has degree at most n−1 in t; every term has a factor t^(d+1). The residual polynomial has degree at most (n−1)−(d+1)=d−1. It is not identically zero because the unique shortest route gives a nonzero lowest coefficient. The covariance has the same signs as this polynomial for positive t.

## Attain every crossing by spacing the activities

Call the two routes short and long, of edge lengths d and d+1 in the line graph. Give the first and last interior vertices on *each* route activities proportional to ε. With all other base activities fixed, every interval strictly extending a route now costs an additional factor of ε relative to that route. The two bare-route terms have the same ε² order. Their signs are opposite. The ratio of short to long magnitudes in the limit is
```
C/t · (F(t)/G(t))²,
```
where F is the independence polynomial on the d−2 vertices outside the closed short route and G is on the d−3 vertices outside the closed long route. The multiplier C is the ratio of products of the base activities on the route interiors. It can be set freely by a constant factor on one of the small boundary activities; that factor does not affect F or G.

On each of the two paths leave the alternating positions (first, third, etc.) active, setting the other activities to tiny positive values. In the limit F and G factor as products of 1+λt over their active positions. There are d−2 active positions in total, with F getting the first, third, etc. slots in an interleaved list and G getting the second, fourth, etc. Give slot i activity R^(−2i) and set C=R. At t=R^(2j), j=0,...,d−1, replacing each 1+R^(2j−2i) by its largest term gives a ratio with exponent
```
1−2j + 2 Σ_(1≤i<j) (−1)^(i+1) (2j−2i) = (−1)^j
```
in base R. Each retained factor is within a factor two of its largest term, so sufficiently large R makes the exact ratio >1 and <1 alternately. First choose the omitted activities sufficiently small and adjust the boundary constant to retain C=R; then choose ε sufficiently small. All inequalities occur at finitely many points and are strict, so they persist with all activities positive. This gives d−1 disjoint sign-crossing intervals, and the degree bound is sharp.

To realize the chosen positive activity proportions by actual vertex choices, put w_i=η λ_i for small enough η>0. Number vertices cyclically so vertex i chooses forward edge i with probability r_i. Its mutual-page probability is r_i(1−r_(i+1)). The map r_i←w_i/(1−r_(i+1)) preserves the cube [0,1/2]^n when max w_i≤1/4. Iterating simultaneously from zero is monotone and converges to a fixed point there, positive at every vertex. Thus the physical activities are η times the designed activities, only rescaling t. The common reward remains a single scalar.

## Exact checks

For d=3 through 13, the alternating signs were checked by expanding every witnessed interval as a finite sum of powers of R at the prescribed t. Compare the leading nonzero coefficient to the sum of absolute lower coefficients after multiplication by R; strict dominance certifies each sign by integer arithmetic. The resulting [cycle length, sign changes] pairs are:
```
[[7,2],[9,3],[11,4],[13,5],[15,6],[17,7],[19,8],[21,9],[23,10],[25,11],[27,12]]
```
This is a result for positive fixed vertex biases. It makes no assertion that a uniformly chosen incident page on every spine can attain the same oscillation count, and makes no inference about independence of actual prime signs.

# Two undersized guard blocks give the exact tapered sieve optimum

**Result.** In the ordered fine-bin occupancy model for the two composite Gilbreath exits, allow coarse blocks of *any* positive capacity. With target interior occupation r and R=r−1, the minimum sieve parameter is exactly
```
m = ceil((449 R+2)/15).
```
For R=1 this is the previous 31; for every R≥2 it improves on the [all-blocks-at-least-R optimum](https://github.com/eliottcassidy2000/math/blob/af9af369d21d62b717e4c666880ea1b455ba48bf/research/gilbreath_optimal_tapered_occupancy_odd_even_partition_20261215.md), 30R+1. The optimizer uses 29 full blocks and two small exterior guards, not 31 full blocks.

## Lower bound, including arbitrarily many small blocks

For a block of capacity c_i, write b_i=min(c_i,R) and e_i=c_i−b_i. An occupancy avoiding the desired interior block can take both extreme blocks in full and all interior blocks at their clipped capacity. Thus the constraints are exactly e_i+e_j+sum_(i≤t≤j)b_t≤m for every i<j. There must be at least two blocks, since a single block of capacity 8m+1 cannot force an interior occupation. With B=sum b_i and E=sum e_i, the outermost pair forces B≤m. The required total gives E≥7m+1.

Keep and renumber only the k blocks with c_i≥R for an upper bound on E. Each has b_i=R; discarded blocks have e_i=0 and only tighten the interval constraints. Hence
```
e_i+e_j ≤ m−R(j−i+1),  i<j among the k kept blocks.
```
If k≤1 there cannot be E≥7m+1: use any endpoint pair containing the unique block with potentially positive excess. For k≥2 choose a fractional matching of total weight k/2, every vertex of degree one, with every matched interval crossing a middle cut. At k=2l, pair the first l vertices with the last l. At k=2l+1, use half weight on the triangle formed by first, middle, last, and match the remaining left vertices to the remaining right vertices. For either choice the sum of weighted distances is floor(k²/4): each edge's length is the sum of its two distances to the midpoint. Adding the pair constraints gives
```
2E ≤ k m − R (2 floor(k²/4)+k).
```
Feasibility requires k>14 and (k−14)m≥R(2 floor(k²/4)+k)+2. For even k=2l, subtracting 30(k−14) from the coefficient of R gives 2(l−14)(l−15)≥0. For odd k=2l+1 the difference is 2(l−14)²−1, nonnegative except at k=29. Thus all other k force m≥30R+1. At k=29 the inequality gives the proposed minimum.

## A matching construction at 29 full blocks

For R≥2 set m=ceil((449R+2)/15) and d=m−29R. Here 2≤d≤R. Put f=floor(d/2), g=ceil(d/2). The 29 main blocks, indexed i=1,...,29, have capacity
```
R + R min(i−1,29−i) + (f if i≤15, g otherwise).
```
Add outer blocks of capacity f on the left and g on the right. They are strictly below R. The sum of all clipped capacities B is exactly m. For two main blocks on opposite sides of the midpoint the endpoint cost is exactly m, and the center-to-left costs are at most m because 2f≤f+g. For two blocks strictly on the same side, the distance calculation leaves at least R slack, which covers the possible one-unit imbalance 2g−(f+g). For a left outer endpoint against main block j the cost is f+jR+e_j≤m; for a right outer endpoint it is g+(30−j)R+e_j≤m. The two outer endpoints cost exactly m.

The sum of main excesses is 196R+15f+14g=floor((29m−449R)/2), meeting the lower-bound accounting exactly. So B+E≥8m+1. Trim surplus bins if necessary: all interval constraints are monotone under trimming, and removing bins cannot destroy a guarantee against all bad occupancies at the fixed threshold m+1. At R=1 use the previously proved all-full construction with m=31, since positive sub-R capacities do not exist.

For instance R=17 gives 509 rather than 511, with exterior guards of 8 fine bins each. The proposed arrays were tested against 929,535 endpoint inequalities for R=2,...,2000 before trimming.

## The prime-sieve transfer and its limit

The [logarithmic two-exit guard construction](https://github.com/eliottcassidy2000/math/blob/36f7bab9e0a92f460ef55d2e0e6cc3a949976cb1/research/gilbreath_partitioned_actual_composite_exits_logarithmic_guards_20261215.md) uses fixed disjoint coarse intervals with a distinct constant-weight mark per interval. Seven marking primes yield 35 weight-three labels, enough for all 31 blocks. Split the candidate tuple into 8m+1 equal fine parts as in [Banks–Freiberg–Maynard, Theorem 4.3(i)](https://arxiv.org/pdf/1404.5094#page=10), and assign their intervals using the new capacities. Having at least m+1 parts with one prime forces the same marked interior and external blocks. The small guards do not weaken the reflection logic: the two extreme block labels are still different from the interior label and force both composite candidates. The [count by summing unused phases](https://github.com/eliottcassidy2000/math/blob/05ce581a43fd891b4f3c01eb2e40823a601e8684/research/gilbreath_composite_exit_guard_height_count_all_unused_phases_20261215.md) can use this fixed partition too; it does not make the sieve's constants uniform in r.

The [translated address fold atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/translated-address-fold/README.md) suggested separating the interior capacity from marks at the two extremes. The [folded collar translation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/translations/gilbreath/sharp-coupling-free-collar-residual.md) retains the ordered extremes, which is why the matched interval constraints apply. The [Gilbreath target sheet](https://github.com/eliottcassidy2000/each-problem/blob/main/gilbreath/README.md) points out the outstanding requirement: control at the row beginning with 2. This is optimal only for the stated ordered occupancy guarantee, not a new wall theorem or a lower bound on all prime constructions.

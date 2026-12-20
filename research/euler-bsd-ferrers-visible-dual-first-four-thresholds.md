# The opposite end of the Ferrers box: first four visible dependencies

[The erasure compression theorem](https://github.com/eliottcassidy2000/math/blob/359b8057dd494e7a7fea5abd53dceca83171b9de/research/heraclitus-bsd-rainbow-box-ferrers-worst-erasure-hierarchy.md) and [the two-shortest-axis penalty](https://github.com/eliottcassidy2000/math/blob/d080f34c14a41ab598a852a7707810c4529cbc4e/research/hadamard-bsd-rainbow-box-two-shortest-axes-one-cell-penalty.md) concern the bottom of the hidden-mark hierarchy. Looking from the other corner gives a different exact measure: **the smallest visible sets with j redundant constraints**. Over any field, set N=∏n_i and R=N−∏(n_i−1). The number of hidden degrees for t visible cells is R−t plus the number of dependencies among the t visible reads. By Ferrers compression there is a maximizing visible set that is a downset after reversing all coordinates. For such a set the number of dependencies is exactly its number of points having no coordinate zero.

## Exact dilation cost for a given interior shape

Let S be the downset of those strictly positive visible points after subtracting one in every axis. It sits in the box of side lengths n_i−1. For each s∈S the visible set must contain the downset below s+(1,…,1). The union of these downsets is the unique least visible set with that S. Its cardinality is exactly
```
∑_(s in S) 2^[r−|supp(s)|].
```
Indeed the map from the visible set to S takes each coordinate x_i to max(x_i−1,0). Over a zero coordinate of s there are two choices, 0 and 1; over a positive coordinate only one. The positive part of the resulting visible set is exactly S shifted up by one. A set with more than j interior points can be cut to an ideal of exactly j by removing maxima, lowering cost. This turns the near-full-erasure problem into a weighted Ferrers growth problem with a discount for each active direction.

## Thresholds j=1 through 4

Assume at least two axes have length ≥3. The minimum t for j=1,2,3,4 is respectively
```
2^r,   3·2^(r−1),   4·2^(r−1),   9·2^(r−2).
```
For j≤3 an ideal besides the origin can only contain single-direction points: a point with two positive coordinates already forces a four-point downset. The two axes with room for one active step each give the size-three ideal. At size four, any ideal with a point of support two is forced to be {0,e_i,e_j,e_i+e_j}; its discounted cost is 1+1/2+1/2+1/4 times 2^r. All other four-point ideals cost 1+3/2 times 2^r, strictly more. Thus the first directional distinction at the visible end is an exact *square* saving, not a third-line penalty. If only one axis has length ≥3, the allowed S is a line: for every feasible j the threshold is (j+1)2^(r−1). If no axis has that length, only j=1 is feasible.

This is a finite erasure result, and the counts classify worst visible sets only up to compression, not every named pattern. The weighted dilation can also be used over finite abelian groups via the existing subgroup compression theorem, replacing a dependency count by the logarithm of the maximum completion count relative to the independent-read baseline.

## Exact binary formula, and what happens beyond the available axes

Let a count the original axes of length at least 3 (the axes on which the shifted interior can take value 1). For every feasible j the following is a lower bound, and for 1 ≤ j ≤ 2^a it is attained:

    2^r F(j), where F(j) = sum_{0≤i<j} 2^(-popcount(i)).

Indeed, encode each chain coordinate of S in a separate block of ordinary binary digits. Turning off bits decreases the chain coordinate, so the image is a Boolean downset. Its popcount is at least the original number of nonzero coordinates. Thus the image costs no more than S at weight 2^(-rank). The first j masks in binary order minimize this rank cost among all Boolean downsets of size j, by the tail theorem below. If j ≤ 2^a, that initial segment fits on the units positions of the available axes, where popcount equals support. Dilating it gives equality.

The first eight prices when r=a=3 are 8,12,16,18,22,24,26,27. The quick recursion reads

    F(2^k+s) = (3/2)^k + F(s)/2    (0 ≤ s ≤ 2^k),

by the leading bit. Equivalently the second block again has the old profile at half the weight. The exact price for j=2^k, k≤a, is 2^(r−k)·3^k. The same 3^k as a Rule 90 single-seed Pascal pattern counts the choices of a submask inside each of the 2^k masks: each of k bits is absent from both, present in the mask only, or present in both. In the dilation count this is also the three permissible visible coordinates 0,1,2 on each free axis. This is an exact finite counting dictionary, not a claim about consecutive primes.

### Binary initial segments maximize every upper rank tail

Define T_k(n) as the number of integers 0≤i<n of popcount at least k (T_k(n)=n for k≤0). We claim for u≥v≥0,

    T_k(u+v) ≥ T_k(u) + T_(k−1)(v).

Use induction on u+v, with v=0 immediate, u=v=1 immediate from the two masks 0,1, and all k≤0 automatic. Split by parity using T_k(2x)=T_k(x)+T_(k−1)(x) and T_k(2x+1)=T_k(x+1)+T_(k−1)(x). For (u,v)=(2x,2y), apply induction to (x,y) at k and k−1; for (2x,2y+1), use (x,y+1) at k and (x,y) at k−1; for (2x+1,2y), use (x+1,y) at k and (x,y) at k−1. For (2x+1,2y+1) with x=y use (x+1,x) at both thresholds. If x>y use (x,y+1) at k and (x+1,y) at k−1. In the latter case the surplus is the rank-exact indicator T_(k−1)(x+1)−T_(k−1)(x)−T_k(x+1)+T_k(x), which is nonnegative.

Slice any Boolean downset along one bit. The upper slice is contained in the lower, so their sizes satisfy u≥v, and restoring the bit on the upper slice raises its ranks by one. Induction on dimension and the inequality give the desired simultaneous tail maxima. Any decreasing function of rank is minimized by maximizing these tails (take successive differences of its values).

### Equality for power-of-two thresholds

For j=2^k the only minimizing compressed interior shapes are unit k-cubes, up to the axes used. The strictly decreasing weights force equality in all the tail bounds, hence in the sum of ranks, which counts internal edges of a downset. The internal-edge bound j log₂(j)/2 and its equality case follow by splitting off a coordinate: sizes u≥v yield v crossing edges, and the two inductive bounds plus v are at most j log₂(j)/2 by the binary entropy inequality h₂(v/j)≥2v/j. Strict concavity gives equality only for v=0 or u=v, in which case nested equal slices coincide. Induction gives a coordinate cube. A freely varying bit above the units bit of a chain coordinate forces the units bit free too, since the chain contains 1 beneath that higher-bit value. Both bits would then appear together, making the support-to-popcount inequality strict. Thus free bits must be on distinct original unit axes. This classifies compressed minimizers only.

### Two active axes: exact answer even outside the binary range

If the two active interior side lengths are A and B, for all 1≤j≤AB the price is

    2^(r−2) · (j+1+min(u+v)),
    with 1≤u≤A, 1≤v≤B, uv≥j.

An ideal of footprint u by v has the origin, u+v−2 nonzero axis points, and j−u−v+1 other points. Their weights in quarter-units are respectively 4, 2 and 1. Conversely a minimizing footprint satisfies u+v−1≤j: otherwise shorten a side u≥2; (u−1)v≥u+v−2≥j, a contradiction. Fill the two rays, then add cells to the rectangle in downset order until size j. For example, with 3-by-3 interior sides, j=5 costs 11 in two axes, whereas the unconstrained Boolean lower bound is 11 too; at j=7 the constrained price is 14 versus the Boolean lower bound 13. The two-axis rule includes both.

Independent small check: all 980 ideals in the 3-by-3-by-3 interior recover the eight binary prices above.

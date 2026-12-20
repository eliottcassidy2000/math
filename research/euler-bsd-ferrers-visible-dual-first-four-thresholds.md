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

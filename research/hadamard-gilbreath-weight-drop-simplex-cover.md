# Exact weight-drop criterion for joint discounted coverage

The [stride-three tetrahedron](https://github.com/eliottcassidy2000/abstract-structures/blob/e486202639dc821cff6816f68308b6346df5d1c7/abstract-concepts/gilbreath-stride-three-weighted-tetrahedron.md) has the sharp full-coverage threshold r=3/4 for geometric weighting. The entire schedule matters for nongeometric weights, but there is still an exact one-line test, with a constructive map. It applies to the four freely programmable visible states of that register (initial visible pair fixed, hidden lanes not fixed).

Let a_0≥a_1≥...≥0 be a weight-drop schedule of total mass one, and let v_1,...,v_Q be simplex vertices. The set of weighted means sum_j a_j v_{d_j} over free digit sequences is the whole simplex **if and only if**
```
(Q−1) a_j ≤ sum_(i>j) a_i    for every j.
```
The same criterion with Q=2 controls each individual sign character of the tetrahedral register, but not the Q=4 joint report.

## Constructive direction and matching obstruction

Work in barycentric coordinates. At step j the remaining demand totals a_j+sum_(i>j) a_i, so some coordinate is at least this total divided by Q, hence at least a_j. Assign digit j to such a coordinate. All remaining demands stay nonnegative and tend to zero because the remaining total tends to zero. This constructs an address, not just coverage by compactness.

For necessity, suppose a_j>sum_(i>j) a_i/(Q−1). Pick Q−1 demands all equal to b with
```
sum_(i>j) a_i/(Q−1) < b < min(a_j,1/(Q−1)).
```
Give the remaining coordinate demand 1−(Q−1)b. The first j+1 drops are each at least a_j and cannot go to any of the Q−1 small coordinates. Yet their total demand is larger than the entire future budget. This proves impossibility in an open region of the simplex, not just at one point. The simplex criterion applies equally to schedules presented out of order when the digits are independently free: reorder the weights before applying it. Fixed full lane state can force the first digit into an edge instead, and that extra constraint is not covered by the free-digit criterion.

## Power weights and the intermediate distance

For weights w_j=(1+j/L)^(-p), p,L>0, the normalized drops a_j=w_j−w_(j+1) are decreasing. Their ratio to the remaining mass including themselves is 1−((L+j)/(L+j+1))^p and is largest at j=0. So the sharp full simplex condition is
```
(L/(L+1))^p ≥ 1−1/Q.
```
The same calculation applies when a fixed stride rescales L. Thus a genuinely joint threshold remains even under power weighting: Q=2 uses 1/2, Q=4 uses 3/4. A dyadic or exponential clock isn't needed for this separation.

One geometric subcritical range is also explicit. If 1−1/(Q−1)≤r<1−1/Q, the barycenter's exact TV distance in **barycentric coordinates** from the attainable set is 1−r−1/Q. The first drop is 1−r, so its coordinate alone gives that lower bound. Refuse to use that coordinate again, and distribute the remaining r equally among the Q−1 others by the already-proved coverage criterion on that smaller simplex. This attains the lower bound. For the tetrahedron this gives the exact barycentric gap on 2/3≤r<3/4, rather than just the absence of the center.

These bounds apply to arbitrary residue tapes. On actual consecutive primes the same reads are defined, but the construction does not claim prime tapes can realize the chosen digits. The proof isolates the part of the obstruction caused by weighting alone, before using any prime-specific restriction.

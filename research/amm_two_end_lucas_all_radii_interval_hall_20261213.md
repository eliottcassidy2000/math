# Two-ended Lucas matching at every swap radius is an interval Hall problem

This generalizes the [finite two-pair formula](https://github.com/eliottcassidy2000/math/commit/9409f4118c0a84326e5e207f36ee818f5947e7cb),
and incorporates the [sharp critical radius](https://github.com/eliottcassidy2000/math/commit/8f1fd877f51f6b8030ceaff645889413f23566b9)
and [last isolated bank](https://github.com/eliottcassidy2000/abstract-structures/commit/91d74d1ab88fe599beb9ed287e56af41d32ec3b7)
as special comparison cases. For arbitrary finite end width a,
gap size m, weight w and allowed radius q, there is an exact
weighted interval algorithm with O(a²) arithmetic operations
per layer once the binomial counts are available. It works
even far from the near-balanced bias and with no spare gap.

Let H be the XOR of the two end-block ANDs. An allowed edge
pairs a cold word (H=0) with a hot word (H=1) of the same
weight and at most q transpositions away.

## Occupancy chart

Group hot words by incomplete-end occupation t=0,…,a−1,
with weight h_t=2 binom(a,t)binom(m,w−a−t); omit zero groups.
A cold unordered occupancy bank (i,j), i≥j, has weight
(2−[i=j]) binom(a,i)binom(a,j)binom(m,w−i−j). It is either
(i,j)=(a,a) or i,j<a.

A partial cold bank with i≥a−q meets exactly the interval
of hot banks

    j−q ≤ t ≤ i+j−a+q,

clipped to 0,…,a−1 and the nonempty hot support. If i<a−q
it has no neighbor. The both-full bank meets t≥a−q. Indeed
filling the more occupied end needs a−i ones and is always
at least as good as filling the other. If the incomplete end
loses j−t ones, distance is max(a−i,j−t); if it gains t−j
ones, distance is a−i+t−j. These lower bounds can be attained
by moving exactly the required ones between the three parts
(the gap supplies or receives the net adjustment). The both-full
case merely empties a−t places from one end into the gap.
Existence of both occupancy banks is the only capacity
requirement.

Every occupancy bank is an orbit under within-block permutations,
gap permutations and end reflection. Averaging a fractional
vertex cover makes it constant on each bank, and each nonempty
bank relation gives exactly one cover inequality. Conversely
covers of the bank graph lift. As in the length-one argument,
minimum fractional cover equals minimum integral cover on this
bipartite weighted graph by shared-threshold rounding. So the
largest matching size for real words is the weighted bank
matching size, not just a relaxation.

## Hall defects are a weighted union of disjoint intervals

Let I be the total weight of isolated cold banks. For each
nonempty consecutive interval J of hot banks define

    P(J) = weight of nonisolated cold banks with N(c) contained in J
           − hot weight in J.

For any set of cold banks its set of neighbors decomposes into
disjoint separated hot intervals. Each of its nonisolated
banks belongs wholly to one of those intervals, so the Hall
deficit is at most I plus the sum of their profits. Conversely,
for any selected separated hot intervals take all cold banks
contained in them and all isolated banks. Their actual
neighborhood is a subset of the intervals; the deficiency
is at least I plus the selected profits. These two comparisons
give equality.

Compress the consecutive nonzero hot support in order.
Let D(r) be the highest profit for intervals ending at or before r.
With D(r)=0 for r<0, compute

    D(r) = max(D(r−1), max over l≤r of [D(l−2) + P([l,r])]).

The optimum matching size is total cold weight minus I minus
D(last). The use of r−2 leaves one unselected bank between
components. All profits can be read from one two-dimensional
prefix-sum table on the left and right endpoints of cold
neighborhoods and a one-dimensional sum of hot weights.
The table and the recurrence are both O(a²). With no hot
banks, the optimum is zero.

Thus the full fair-acceptance polynomial is exact: use twice
this matching size as the coefficient of θ^w(1−θ)^(n−w).
If all we want is the smallest radius attaining the
unrestricted optimum in a specified layer, the same algorithm
supports monotone binary search over 0,…,2a. At radius 2a any
two nonempty banks can meet; within-bank permutations lift
the resulting complete bank graph. No online deadline or
sufficient prime-gap law is asserted.

Independent finite check: 844 comparisons with the explicit
word matching graph through n=10, all feasible end widths,
weights, and radii from 1 through min(2a,n).

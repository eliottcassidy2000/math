# The two-half tournament is optimal in the critical window

2026-12-10. This closes the factor of two between the
[occupancy threshold](../chan_pak_outlier_path_count_occupancy_threshold_20261210.md)
and [the distinct-slot upper envelope](https://app.slack.com/archives/C0CR5PHT4LR/p1796898022603409).

**Theorem.** Let a tournament have a transitive backbone of size n and k outliers.
Put r=k+1, b=1−1/r. If u_k=n/(2r)−log k→u, with k→∞ and u finite, then
```
max_T h(T)/(k! r^n) → exp(−2 exp(−u)).
```
The same limit holds if the maximum is restricted to strong tournaments.
This is an extremal height theorem, not an exact-count selector.

## 1. Recover order before applying negative association

A random presentation chooses the outlier order uniformly, then independently
assigns each backbone vertex to one of the r slots uniformly. Its validity
probability is the normalized path count. Fix the outlier order, with all
estimates below uniform in it. Write A_i for the set of backbone vertices beaten
by outlier i and B_i for its complement. If all slots are nonempty, the
successor slot must have its first vertex in A_i and the predecessor slot its
last vertex in B_i. Fully empty slots have total probability at most r b^n=o(1),
so the outlier-outlier arcs can affect the limit by at most o(1).

Take a prefix P and a suffix S, both length m=floor(3n/8). Call an outlier
early-bad if |P∖A_i|≥n/16, and late-bad if |S∖B_i|≥n/16.
Suppose that at least k^(31/32) outliers are early-bad. Their successor slots
are distinct. Count Z of these slots that receive no member of P∩A_i.
In any of these slots, if the prefix is present at all, its first assigned
vertex is the first vertex of the slot, so the path fails. Let E count the
slots (even among all r slots) with no prefix vertex. Then success requires
Z≤E, even if empty full slots are allowed.

For separate slots, absence indicators of specified sets have nonpositive
covariance: for a backbone vertex in both sets, the joint absence factor
1−2/r is at most b², and for vertices in only one set the factors agree.
Independence over backbone vertices gives Var Z≤EZ. Furthermore
```
μ = EZ ≥ k^(31/32) b^(m−n/16) ≫ k^(11/32),
EE ≤ r b^m ≪ k^(1/4).
```
Here b^n = k^(−2) exp(−2u_k)(1+O(log k/k)); the constants are uniform for u_k
in a compact interval. Chebyshev and Markov give P(Z≤E)≤4/μ+2EE/μ=o(1),
uniformly. The same proof from the last vertex in the suffix applies if there
are at least k^(31/32) late-bad outliers.

This step is why the overlap that seemed to save a factor two cannot persist:
a board that works with positive probability must align almost every outlier
with both ends of the backbone, even before we have picked its optimal cut.

## 2. Count both requirements on each surviving slot

Otherwise there are fewer than 2k^(31/32) bad outliers (early or late).
Discard the at most two slots incident to each bad outlier. On every retained
interior slot between i,j, keep both tests: hit A_i and hit B_j.
For boundary slots keep their single test. These tests are necessary if
there are no fully empty slots. Their marginal failure probabilities are
b^|A_i| and b^|B_j|. For a retained interior slot, the simultaneous failure
probability is
```
b^|A_i ∪ B_j| ≤ b^(2m−n/8) = O(k^(−5/4)).
```
The inequality uses disjointness of P and S and goodness of both outliers:
retained sets contain all but n/16 elements of P and S respectively.
Summing the intersection discounts across slots thus costs o(1).

At least k−6k^(31/32) outliers have both their slots retained: only a bad
outlier or one of its two neighbors can fail this. Each of these outliers
contributes at least 2b^(n/2) to the sum of the marginals by convexity:
|A_i|+|B_i|=n. Therefore the sum of the retained *slot* failure probabilities
is at least 2(k−6k^(31/32)) b^(n/2)−O(k^(−1/4)).

The slot hit events are increasing functions on disjoint coordinates of the
independent one-hot assignment vectors; their joint probability is at most
the product of their marginal probabilities. For completeness, a single
one-hot vector is negatively associated: for disjoint coordinate sets and
increasing f,g, subtract their values at zero, so the nonnegative increments
cannot both be nonzero. Independent concatenation preserves negative
association by conditioning on one block, then using the covariance inequality
on the other block for the resulting increasing expectations. Apply induction
to the nonnegative increasing slot indicators and their product.
Hence uniformly in the board and outlier order,
```
P(valid) ≤ exp(−2(k−6k^(31/32)) b^(n/2)+O(k^(−1/4))) + r b^n
```
in the good case, and o(1) in the bad case. This gives the upper bound.

## 3. Matching construction and scope

Orient every outlier to beat the first floor(n/2) backbone vertices and to
lose to the rest. The resulting board is strong when the halves are nonempty.
For validity away from empty full slots, the first half must hit each of
the k successor slots and the second half each of the k predecessor slots.
These occupancies are independent. For either half of size a=n/2+O(1), the
number M of missing required slots satisfies
```
E(M)_j = (k)_j (1−j/r)^a → exp(−ju)
```
for every fixed j, giving P(M=0)→exp(−exp(−u)) by Bonferroni bounds.
Their product gives the claimed limit.

The mechanism uses ordered endpoints to make large overlaps prohibitively
expensive, then uses the unordered slot-hit structure to control the
simultaneous count. It does not assume that an arbitrary board is monotone,
nor that the maximizer is unique. It rules out exploiting overlap to raise
the limiting height above the balanced construction; realizing all individual
odd heights requires a separate selection argument.

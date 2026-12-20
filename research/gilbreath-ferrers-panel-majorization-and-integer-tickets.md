# Both majorization extrema and exact integer ticket counts for Ferrers panels

[Euler's least-skew cap](https://github.com/eliottcassidy2000/math/blob/de0c8901514f20e6830d0f86dfaf5f23e2ded8c9/research/euler-ferrers-least-skew-weighted-panels.md) uses the sorted-panel condition p_j <= t+sum_(i<j) p_i, with t=r/(1-r), at a strict marginal class. It governs *all* sorted prefixes at once. In particular this gives the highest and lowest possible Shannon entropy of the label bank, and a version with no fractional tickets.

## Real weights

Let S_k denote the sum of the k smallest weights, S_0=0 and S_m=1. Feasibility permits zero weights provisionally; they can be interpreted as inactive labels. Put U_k=t(2^k-1). Iterating the growth inequality both ways gives
```
max(0,(1+t)/2^(m-k)-t) <= S_k <= U_k.
```
The lower bound sequence itself is convex, has the correct endpoints, and satisfies S_k<=2 S_(k-1)+t. Its increments are the simultaneously most unequal feasible weights. If it has zero increments and all labels must be positive, take a convex combination with any strictly positive feasible vector to approach it. Such a vector exists whenever the nonnegative problem is feasible: normalize the positive geometric vector (t,2t,...,2^(m-1)t) to sum one.

For the other end choose B so that w_i=min(B,2^(i-1)t) sums to one (if all entries saturate, the list is still unique). It is feasible. Let k be the last index before the flat suffix. This vector attains U_i for i<=k. Every other feasible prefix graph is convex, so between k and m it lies below the straight chord from its own S_k<=U_k to S_m=1. The proposed vector attains that chord from U_k. It therefore maximizes every ascending prefix simultaneously, i.e. it is majorized by every feasible vector. The lower sequence has the reverse order. Consequently the upper and lower prefix vectors give the maxima and minima of every Schur-concave statistic, including Shannon and positive-order Rényi entropies, switching which vector is best for a Schur-convex statistic. This is stronger than optimizing one largest weight.

## Integer tickets

Suppose m positive labels must be implemented with N equally weighted tickets, each assigned a label. A label has n_i>=1 tickets, sum N. The exact growth condition is n_i<=T+sum_(j<i)n_j with T=floor(Nt). The test is
```
m <= N <= (2^m-1) T.
```
Necessity is immediate. For sufficiency and least inequality, take the next geometric entry 2^j T while it is no larger than the floor of the current remaining average. Then balance the remaining suffix into adjacent integer weights, smaller weights first. At the first nonsaturated entry its allowed upper bound is at least the ceiling of the remaining average, and the later growth bounds can only increase. The output is sorted and positive. This proves sufficiency. It also proves majorization optimality: the initial geometric prefixes are saturated; in a sorted integer suffix of length L and mass M, a k-prefix has largest possible sum k floor(M/L)+max(0,M mod L-(L-k)), attained by the balanced suffix. This bound increases by at most one when M increases by one. Therefore losing one unit in the prefix before the suffix cannot increase any later total prefix, even though it frees one unit inside the suffix.

For most inequality the simultaneous minimum is
```
S_k = max(k, ceil((N+T)/2^(m-k))-T).
```
The first term enforces positive tickets and the other follows by growing to N from the prefix. These lower bounds are jointly attained: the rounded exponential term is convex in integer k (its successive differences are nondecreasing, since ceil(2x) is either 2 ceil(x) or 2 ceil(x)-1), and maximum with k preserves discrete convexity. Each branch at k is at most twice its preceding branch plus T, hence the maximum is as well. This is a sorted feasible ticket vector with the required endpoints. Exhaustive independent recursion over 1<=N<=27, 1<=m<=6 and 1<=T<=N verified both prefix extrema in all 1,723 feasible triples.

For example at rho=3/8, t=75/437. Three positive labels require at least six tickets: T=0 for N<=5, while T=1 at N=6 and (1,2,3) works. More generally the displayed ticket test, not rounding the real least-skew vector, decides each finite N. All these statements are about synthetic Ferrers schedule readouts, not actual prime differences.

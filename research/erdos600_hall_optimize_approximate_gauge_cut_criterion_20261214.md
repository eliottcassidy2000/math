# Learn the Hall gauge instead of fixing it: an exact LP threshold

For the finite sparse two-parent Hall model, fix the set of rows to keep exact. For any rational tolerance ε≥0, one can decide in polynomial time whether there is a positive magnitude gauge and a gauged proxy for the other rows with physical column error at most ε. Consequently the infimum global error over gauges can be approximated to any prescribed additive accuracy by polynomial-time bisection, with a positive rational gauge and a certificate at the feasible endpoint. The selected row set is not optimized here.

This upgrades the [fixed-gauge congestion LP](https://github.com/eliottcassidy2000/math/blob/01cd5fde0bc5a693aa05f073b96fe7bc8e46bb8c/research/erdos600_hall_approximate_gain_defects_certified_decoder_20261214.md). Neither it nor this result asserts that the proxy error is the exact leakage error. The [contracted-alphabet decoder](https://github.com/eliottcassidy2000/math/blob/3e46f29cf711624d2a060f01a52b5572ff9a9e77/research/erdos600_hall_contracted_active_tree_alphabet_fpt_20261214.md) can evaluate the proxy, while the optimum of the error LP and the oracle's original-output evaluation give the same rigorous ε and 2ε guarantees as before.

## The threshold formulation is linear even when the gauge moves

For an unmarked row e=uv let s_e be its common coefficient after gauging the proxies. The proxy physical entries are s_e/μ_u and s_e/μ_v. Introduce nonnegative error variables b_eu,b_ev. For a **fixed trial ε** impose
```
μ_v ≥ 1,  s_e ≥ 1,
−b_ev ≤ s_e−c_ev μ_v ≤ b_ev,
Σ_(e incident to v, unmarked) b_ev ≤ ε μ_v.
```
All constraints are linear. The first two lower bounds lose nothing: initially they only need to be strictly positive, and multiplying all scaled unknowns by one positive factor changes no physical coefficients. The last bound is precisely the physical induced ℓ¹ column norm error after multiplying each column's inequality by its own μ_v. Conversely any feasible solution returns the desired positive proxy and gauge; marked and one-parent rows are untouched. For rational ε a basic feasible solution can be found with polynomial-bit rational data. No assertion of a polynomial-bit exact minimizing ε is needed: ε is fixed in the feasibility LP, not optimized as a simultaneous variable in a bilinear constraint.

Feasibility is monotone. The ungauged choice μ_v=1 and s_e=min(c_eu,c_ev) gives a finite rational upper endpoint, at most the maximum old column sum, after a common scaling if needed. Bisection to tolerance δ gives a feasible proxy with error at most inf ε+δ, whether or not the infimum is attained. If ε is below the smallest unmarked coefficient and an improving precise optimizer stays in this range, one can also normalize one μ per connected component and bound all ratios along paths above and below, giving compactness and attainment there.

## What a violated tolerance means for a proposed gauge

For fixed μ define each unmarked edge supply d_e=|c_eu μ_u−c_ev μ_v|. A common coefficient outside the interval between its two originals is never necessary. Inside the interval it splits d_e arbitrarily between its two endpoint errors. Sending edge supplies to their endpoints with capacities ε μ_v gives an exact max-flow formulation. Its Hall condition reduces to vertex subsets:
```
Σ_(e with both ends in U, unmarked) |c_eu μ_u−c_ev μ_v|
    ≤ ε Σ_(v∈U) μ_v                 for every U.
```
Necessity charges all internal supplies to U. For sufficiency any set of edge nodes has available vertices U given by its endpoints, and all of those supplies are among the left-hand terms for U. This gives a min-cut diagnosis at a fixed gauge and the identity
```
inf_global ε = inf_(μ>0) max_(nonempty U)
     [Σ_(e⊆U, unmarked) |c_eu μ_u−c_ev μ_v|] / [Σ_(v∈U) μ_v].
```
It retains congestion from multiple mismatches hitting the same columns; bounding each cycle's multiplicative discrepancy alone does not imply these inequalities at the same ε.

For example, with two parallel rows whose two coefficients are (1,1) and (1,4), set μ_u=t μ_v. Only the subset U of both vertices has nontrivial load, and the objective is (|t−1|+|t−4|)/(t+1). The all-one gauge has optimum 3/2. The globally tuned gauge t=4 lowers it to 3/5, with both endpoint loads tight. Thus optimizing just the row splits for a guessed gauge can certify a strictly worse error than this threshold LP.

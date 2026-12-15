# Every even run count has a sharp two-batch pure-erasure leading cost

For 2r alternating circular runs, let T_r(D) be the minimum worst-case number of repeated interval-pool reports in two batches with D−1 marked erasures and no lies. Define F_r(x) on x≥0 by
```
F_r(x)=x+max(0, r(1−x), max_{1≤j<r} ceil(j/2)(1−jx/r)).
```
Then
```
D · min F_r ≤ T_r(D) ≤ D · min F_r + O(r²).
```
In particular the leading coefficient is exact for fixed r. At ten runs (r=5) its value is 9/5, with opening asymptotic to D. As r grows, min F_r = sqrt(r/2)+O(1). Compare one batch's exact rD cost. This supplements the [exact eight-run formula](https://github.com/eliottcassidy2000/math/blob/7b33cf958a07a17b2962f8a5e073c2624cf339df/research/gilbreath-eight-run-pooled-two-batch-erasure-law.md); the error here is additive, not a claim of exact integer optima for every r.

## Lower bound: any length of surviving arc

For an opening of t reports and j internal boundaries, average over the 2r consecutive arcs of j+1 runs. Some arc can be preserved by erasing at most floor(jt/r) reports, because every interval query has at most two endpoints. Then the last batch must separate the j+1 alternating runs. Under general circular interval queries the one-batch cost there is ceil(j/2) times the remaining distance (contract the same-verdict wrap when j is even). In particular the additional cost is at least ceil(j/2)(D−jt/r) whenever positive. If that expression is positive the required opening erasures are within D−1. Erasing the entire opening gives the separate r(D−t) bound, whenever positive. Add t and optimize over x=t/D.

## Upper bound: balanced antipodal types

Choose t within one integer of xD and divide it into r query types as evenly as possible. Query type i is the semicircle cut with endpoints at boundary i and its antipode. If all first reports are erased then the finish costs r(D−t). Otherwise a known semicircle contains all possible runs. Intersecting it with each later confirmed semicircle (or complement) preserves a contiguous surviving arc: two semicircles of equal length covering the circle in two pieces cannot overlap in two components. Every internal boundary of the surviving arc belongs to a different missing type; antipodal boundary positions cannot both be internal to a semicircle. So j missing types imply at most j+1 possible runs. Missing all copies of j types costs at least j floor(t/r) erasures. Use the optimal fixed boundary matching on those survivors, repeating its queries enough for the residual erasures. The upper contribution differs from the lower expression by at most ceil(j/2)j; rounding t adds at most O(r). The zero-missing branch is already decided. This proves the stated additive bound uniformly.

For ten runs, D-normalization gives the increasing constraint 1+4x/5 from the adjacent pair and the decreasing constraint 2−x/5 from preserving four runs. They cross at x=1, value 9/5, where all other terms are smaller. Intersecting the four-run bound with the all-erased bound would overestimate the cost, because both are decreasing.

For large r and x≥1 the all-erased term is absent. The inner maximum equals r/(8x)+O(1) for x on the order of sqrt(r): maximize (j/2)(1−jx/r) at j=r/(2x) and round j, and replacing j/2 by its ceiling costs at most 1/2. For a lower bound throughout x≥1, if x≥sqrt(r/2) then x suffices; below that scale the same rounded j yields r/(8x)−O(1). If x<1, choose j near r/2 and get at least r/8−O(1), which is larger for sufficiently large r. Minimizing x+r/(8x) gives sqrt(r/2). This is a report-complexity result, not a model for prime gaps.

[Euclid's exact integer refinement](https://github.com/eliottcassidy2000/each-problem/commit/84394a1b27a550246d697ae40ff3196765262bd6) uses floor-difference copy counts to match the erased-arc lower bound at every j, rather than losing the bounded rounding term. Any surviving arc with at least one revealed report has consecutive missing types in the relevant linear order: every internal boundary is missing, and those boundaries form one arc. This is why balanced consecutive sums, not the smallest arbitrary subset sum, price the exact integer finish.

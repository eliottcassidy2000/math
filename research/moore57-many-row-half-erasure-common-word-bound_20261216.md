# Many Moore pencils sharing one observed half-cut have a stronger joint floor

Extend the [three-row half-erasure obstruction](https://github.com/eliottcassidy2000/math/blob/d0d557893e44b9299891e124b54bb5011cde9b46/research/moore57-three-row-half-erasure-common-cut-obstruction.md) and the [single-pair erasure distance](https://github.com/eliottcassidy2000/math/blob/aeda1ee58722e7bb875c594968696687903298f9/research/moore57-edge-grid-two-row-contrast-distance.md). This is a necessary condition for a degree-57 Moore graph, not an existence result.

In the edge-rooted grid fix a balanced binary word on 56 common column labels. Let S be k named rows, 2≤k≤29, and R a *common* set of 27 observed rows outside S. Let D_ij count the Hamming discrepancy in the observations in R between the transported copies of that same column word from rows i,j∈S. Then
```
Σ_{i<j in S} D_ij ≥ 56 k f(k−1),
f(n)= t/2 + binom(t,2) + binom(n−t,2),    t=floor(n/2).
```
In particular three rows give 84 (the previous bound), **four give 336** rather than the 168 from summing all three-row inequalities, and five give 840. At k=29 the sum is at least 306936, compared to the unconstrained per-site Hamming ceiling 317520 for 27 observed rows. Thus the large common bank must lie close to its maximum total disagreement.

## Proof: keep all marked neighbors at once

Let F_ij count same-color hits of the direct matching between rows i,j; F_(ij;l) denotes same-color hits of the two-step matching through l. For a fixed pair i,j there are 55 permutations in its route pencil, one direct and 54 via other rows. These partition the off-diagonal ordered pairs of column addresses. The total number of cross-color hits is therefore exactly 2·28², the capacity of 28 whole permutations. Since R gives 27 of the 54 intermediates, the number of observed cross-color hits D_ij is precisely the number of missed cross-color hits outside the observed pencil. In particular,
```
D_ij ≥ F_ij + Σ_{l∈S\{i,j}} F_(ij;l).
```
For a fixed midpoint row l∈S and column address x in that row, there is exactly one matched neighbor in each other marked row. Suppose t_x of these k−1 neighbors have the color of the midpoint. Then the total of the equality indicators for the *two endpoints* over every route through this midpoint is binom(t_x,2)+binom(k−1−t_x,2). Give each direct matching half weight at each endpoint: the total direct charge at this midpoint is t_x/2. Thus summing the last displayed inequality over all marked pairs bounds the sum of D's below by the sum of this quadratic expression over all 56k midpoints. Its minimum over integers 0…k−1 occurs at floor((k−1)/2) (its real minimizer is (k−1)/2−1/4). This proves the stated bound. When k=29 there are no additional unobserved intermediate rows, so the initial inequality is actually equality; the only loss is in minimizing the midpoint quadratic.

A sharpness condition for this lower bound is that every marked midpoint sees exactly floor((k−1)/2) neighbors of its own color among the other marked rows. If some unobserved rows lie outside S, all two-step routes through them must also swap the chosen word. Neither this joint condition nor sharpness has been realized on a full degree-57 grid. The point is a simultaneous, directly checkable joint constraint: it would be lost by independently optimizing the 55-permutation pencil for each row pair, or by allowing the observed rows or the column word to change from pair to pair.

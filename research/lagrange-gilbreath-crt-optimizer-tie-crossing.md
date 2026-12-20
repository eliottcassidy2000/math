# A finite crossing screen for ties in the greedy CRT roster

The [finite greedy roster](https://github.com/eliottcassidy2000/math/blob/3a3fd3ca2930e521b27a89cb76f868283bd2c0a5/research/gilbreath-crt-effective-finite-optimizer-roster.md) and [linear entrance window](https://github.com/eliottcassidy2000/math/blob/0ba46905132bb2c8639b6d8bfc86c09e2d5dbd09/research/gauss-gilbreath-crt-roster-linear-entrance-window.md) leave a possible tie between exact-real sums. Any distinct tied branches must have **crossing sorted partial-sum curves**, with quantitatively balanced signed gap areas. This supplies a rational no-tie test even when their mass intervals overlap.

## An exact difference identity

Consider nonincreasing profiles x and y of nonnegative weights at most 1/64 and of the same total T in [log 2,log 3]. Pad with zeros as appropriate. Common slots can first be canceled from the comparison and then held fixed throughout; T still includes them. Put
```
G(x) = -1 + 4 ∏(1-x_i) - 4 ∏(1-2x_i) + ∏(1-4x_i),
D_i = sum_{j≤i}(x_j-y_j),
g_i = (x_i-x_{i+1})+(y_i-y_{i+1}).
```
In the version with canceled slots, their factors are still included in G.

The [finite pair-transfer law](https://github.com/eliottcassidy2000/math/blob/0e8d121d811ff6e8ab68f9d4147d558b2ad40105/research/gilbreath-carrier-crt-sharp-reciprocal-budget.md) writes W_i for the coefficient of the product of the pair of slots i,i+1 when their sum is fixed. The [compactification proof](https://github.com/eliottcassidy2000/math/blob/4246a9b104248446c9417c07935867b9b6df4137/research/gilbreath-crt-exact-supremum-compactification.md) gives W_i < -1/8 throughout this box; its magnitude is at most 36 by the three product terms. Let z(s)=(1-s)y+sx. The coordinate derivatives differ by exactly -W_i(z)(z_i-z_{i+1}), since the remaining factors exclude precisely those two slots. Differentiating along z, then applying summation by parts, proves
```
G(x)-G(y) = sum_i D_i A_i,
A_i = integral_0^1 [-W_i(z(s))][z_i(s)-z_{i+1}(s)] ds,
g_i/16 ≤ A_i ≤ 18 g_i.
```
All products converge and termwise differentiation is uniform, by summability of x+y and bounded derivatives. The final summation-by-parts boundary vanishes since D_i tends to zero and derivatives are bounded. The integrated series converges absolutely by telescoping the nonnegative g_i. This proves the comparison directly for infinite profiles, without making unequal-mass truncations comparable.

In particular, if x majorizes y then
```
G(x)-G(y) ≥ (sum x_i² - sum y_i²)/16.
```
The sum of squares is strictly larger for distinct comparable profiles: on each finite interval where D_i>0 with zero at the two ends, some g_i must be positive, since otherwise the successive increments of D are constant and cannot rise and return. For a positive interval extending indefinitely the same argument uses convergence D_i→0. The same applies after swapping the profiles. Thus two distinct maximizing prime banks (both G=0 at the same mass) cannot have ordered curves. If L₊ and L₋ denote the sums of |D_i|g_i over positive and negative D_i, a tie forces both nonzero and
```
1/288 ≤ L₊/L₋ ≤ 288.
```

## Exact finite check on two candidate branches

Read the first K sorted slots of each, and obtain rational upper bounds r_x,r_y for their remaining masses. Hypothesize equality of total masses. For i≥K, |D_i|≤max(r_x,r_y), by writing it as a signed difference of the still unread masses. The entire unread signed score, including the comparison across the cut, consequently has absolute size at most 18 max(r_x,r_y)(x_K+y_K). Compute the known L₊ and L₋ through index K−1. If
```
L₊/16 - 18 L₋ > 18 max(r_x,r_y)(x_K+y_K),
```
or the reverse test succeeds, the zero-score branches cannot have equal mass. The products do not need to be recomputed for this test. After a successful cancellation of known common slots, the same inequality works on the shorter profiles when tail caps apply to those profiles. This is sufficient only, not an unconditional tie decision.

A useful obstruction: one bank cannot replace just one of its weights by any alternative set at the same mass and stay optimal. Two tied banks also cannot differ by at most two terms on each side after canceling shared slots: every such equal-mass pair is comparable. More generally, if one side has exactly two terms, the other side must start higher but its first two terms must sum to less than those two. This is a crossing constraint on the actual shifted-prime denominators, not just a second-moment match. For a hostile formal example, the lists (6,3,3) and (5,5,2) have equal mass and equal sums of squares but crossing prefix sums; the test does not turn their two matching moments into equality of scores.

This uses the same sorted-prefix geometry as the archive's [cyclic convex-order uncrossing](https://github.com/eliottcassidy2000/math/blob/0be0fb4c83bc20a21fb19d76d6e7d3aa5ffd639e/05-knowledge/results/slack_seminar_phase_parallel_time_20261209.md), but preserves slope-weighted crossings rather than deleting a geometric matching inversion. It concerns the fixed-carrier CRT models, not prime adjacency or Gilbreath's conjecture.

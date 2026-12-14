# The exact eighth-grid saturation cutoff at {2,3,5,7} is 39/2

**Theorem.** In the mixed-prime cycle-trade spectrum on sheets {2,3,5,7}, every normalized cost in (1/8)Z from 39/2 onward occurs, and **155/8 does not occur**. This answers the last missing-point question in [Ramanujan's construction through 39/2](https://github.com/eliottcassidy2000/math/blob/266bf023a8a534f063db1f4f4741b2eedc4e5cd8/research/ramanujan_mixed_prime_eighth_saturation_45_quarter_20261214.md). All the witnesses on the positive side can use the single unit block. The impossibility on the negative side holds even with arbitrary prime-free blocks and unrestricted legal discrepancy footprints.

## Reduction to one complete chart

Normalize by H=120. A cost with reduced denominator eight requires some block with all four axes high: a binary axis factors out, and with at most three axes the integer sitewise costs have sum even by site parity, giving quarters at worst. Each nonzero block b has normalized cost at least b, and each high 7-slice costs at least 7b, by the [bounded-core norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md). The smallest possible b>1 is 11, so the needed full-denominator block is b=1 at this budget. Its own cost is at least the [certified first eighth 133/8](https://github.com/eliottcassidy2000/math/blob/e2311ba52449e155ba2fe134e6579677a4c3be8a/research/mixed_prime_universal_first_eighth_133_over_8_erdos_20261214.md). Consequently no additional nonzero block can occur at or below 155/8. It remains to exclude one number in b=1.

The 7-direction has just three slices A,−A−D,D, since a higher nonzero level would cost at least 49. Here A and D are balanced arrays on 2,3,5 and D/7 satisfies their exact level divisibilities. In unnormalized array units the 7-prefix bound is
```
||A||₁ + ||D||₁ ≤ 155.
```
The exact total sitewise norm must be 310 for a trade of normalized cost 155/8.

## Complete integer search with an earlier pruning stage

A three-axis balanced array on 2,3,5 has unique shifted-checkerboard coefficients c_d indexed by d=2^i3^j5^k. The fully cumulative prefix at (i,j,k) is d·c_d. By cancellation all eight adjacent orthants have sums of this same magnitude. Therefore a raw mass cap L implies |c_d|≤floor(L/(8d)), and only d≤L/8 are possible. This is an exact coordinate system; finite differences recover the array. See the [first-eighth certificate](https://github.com/eliottcassidy2000/math/blob/e2311ba52449e155ba2fe134e6579677a4c3be8a/research/mixed_prime_universal_first_eighth_133_over_8_erdos_20261214.md) for the divisibility argument.

Apply the bound first to D/7: only d=1,2 fit. Keep the first nonzero coefficient positive, removing exactly the overall sign. This leaves five valid D choices. For each, apply the same coefficient bound to A with cap 155−||D||₁. All addresses fit the 5×4×3 array box (top possible shifts are i=3,j=2,k=1). As coefficients are assigned in descending d, a site whose last incident shifted cube was just assigned is now final. Accumulate its absolute value, pruning as soon as finalized sites exceed the cap. No future coefficient can change these sites. Thus pruning uses the true unfinished footprint, not just a heuristic on coefficient mass. Evaluate the full four-axis maximum on each surviving pair.

The [standalone exact integer replay](https://github.com/eliottcassidy2000/math/blob/16244232cc558eb79a50539e80dbde6559bedcb3/research/mixed_prime_2357_exact_saturation_fugitive_155_over_8_20261214.js) visits 24,983 recursion nodes, checks 11,995 pairs after the directional mass screen, and finds 1,857 arrays at raw norm ≤310 in the selected orientation. Rerunning at cutoff 266 reproduces the previous result: 2,459 screened pairs and a unique eighth footprint at 133/8. The complete eighth numerators through 155, with counts up to sign, are
```
numerator      133  139  143  145  149  151  153
count            1    4    4    1    4    2    3
```
In particular no array has raw norm 310. The known witnesses fill 156 through 171, and the [one-block saturation construction](https://github.com/eliottcassidy2000/math/blob/0a8f40dfb54b53278e5ae30c73e40c2909323327/research/mixed_prime_one_block_weighted_star_dyadic_saturation_20261214.md) covers every subsequent numerator. This makes the global saturation threshold exactly 156/8=39/2 for this bank, not just an upper bound.

The reusable step is to prune by **already finalized physical sites** after taking cumulative-prefix coordinates, then keep the sitewise max for the terminal test. This is an exact finite result in the sheet model, not a solution to the unrestricted Erdős #600 problem.

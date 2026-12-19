# Fixed fold budgets and multi-height boundary observations

[Shannon's fold extension](https://github.com/eliottcassidy2000/abstract-structures/blob/59517a96f2b489687e004b198f29e2a20bd9ad97/research/shannon-gilbreath-two-height-fold-extension.md) attains the two-height distance bound by free absolute folds. It is useful to distinguish two ways this argument cannot simply be copied to a conditioned Gilbreath past: the **number of available folds** can matter, and **four simultaneous assigned heights** can violate a constraint not seen by any of the pairwise distances. Both have exact small examples.

## Every sequence of free crease heights has an integer right-edge model

Let c_0,…,c_(n−1) be arbitrary nonnegative integers. Place nonnegative named gaps

    x_(n−1−i) = Σ_(j=0)^i binom(i,j)c_j,  0≤i<n.

The rightmost gap is c_0. The rightmost entry after j adjacent absolute-difference steps is c_j: the tape decreases from left to right, by the binomial difference rule, and at each step this rule replaces the coefficient list c by its one-step shift. Adding a variable gap u at the right then gives the apex of the resulting cone in exactly the form

    F(u)= | ... ||u−c_0|−c_1| ... −c_(n−1)|.

The result realizes free folds in an integer-gap triangle, with an explicit height cost given by the binomial sum. It does not realize those gaps on actual primes. This is a concrete difference between a free-fold sharpness argument and a claim about the creases available from a fixed prime past.

## A sharp cost already for a single target

For a composition of k≥1 folds with nonnegative integer centers, the preimage of 0 has at most 2^(k−1) distinct inputs: the final inverse of 0 is the single center, and each earlier inverse step produces at most two inputs. For a nonzero target the corresponding upper bound is 2^k. These bounds count input sites, not weights; for uniform weights on a given support they are immediately bounds on the mass that can hit.

All 2^j sites 0,2,…,2(2^j−1) can be sent to 0 in exactly j+1 folds. At each step fold about the integer midpoint of the current endpoints; for this equally spaced list with an even number of points, the result is the odd-spaced-by-two list 1,3,…,2^j−1 of half the length, independent of the previous left endpoint. Continue until reaching a singleton, then send it to 0. For j=0, one fold suffices (or zero if the point was already zero). Thus on these parity-homogeneous supports there is no parity-or-distance escape obstruction without a budget, but with k≤j folds at least half the uniform mass escapes target 0. This also applies to target {0,d} with d odd **and the parity shift fixed so these candidates must hit 0 rather than d**.

## Four height labels: pairwise distance and parity do not suffice

Prescribe outputs (0,1,2,1,2,3) at consecutive inputs 0,1,2,3,4,5. This is already a nonnegative nearest-neighbor walk, so it passes every pairwise parity and distance test. It is not a composition of absolute folds with integer centers.

Indeed, preceding rigid translations or reflections can be normalized away. At its first proper fold there must be an original center c∈{1,2,3,4}. Every symmetric pair about c in the original interval then merges, and can never unmerge in later folds. For c=1 the values at 0 and 2 differ. For c=2 those at 0 and 4 differ. For c=3 those at 1 and 5 differ. For c=4 those at 3 and 5 differ. Thus no first proper fold is possible, while a sequence of only rigid moves cannot give this nonmonotone output. This is an obstruction about simultaneous **assigned** output heights, not a statement about free choice from a four-height set or about the two-height theorem.

## Exact finite optimizer with a proper-fold budget

To optimize a weighted retained mass for any finite height set or list of labels, allow free rigid moves and keep a normalized finite support with min 0 and max w. Different original labels at a merged point are kept together, with their weights, not averaged into a single requirement. At a terminal step test the two orientations of an isometry and all admissible translations; only translations carrying some point to one of the target heights need be tested (or score zero). Enforce the chosen parity shift if required. For each proper first crease c∈{1,…,w−1}, push all masses and labels forward by

    x ↦ |x−c| − min_(supported y)|y−c|

and recurse with the budget decreased by one. Update the tracked parity shift by c+min_(supported y)|y−c| modulo two, since this is the parity shift of the normalized first map. The width strictly decreases. This exhaustive recurrence is exact: an arbitrary rigid segment before a proper crease reduces after normalization to the positive or negative orientation of the same integer interval; either yields the same distances to its corresponding integer crease. Negative-orientation terminal maps and translations that remain nonnegative on the support can be implemented by extra rigid absolute folds. Thus the budget here counts **proper** folds, not the number of literal rows including those rigid folds. The single-target preimage bound above instead counts all literal folds.

The [distance-graph bound](https://github.com/eliottcassidy2000/abstract-structures/blob/abafc6b95d9bb9a78d2795fe787f9192636e9768/research/shannon-gilbreath-paired-escape-distance-flow.md) is still exact in its two-height free-fold scope. The [two-height unequal-pulse calculation](./gilbreath-two-unequal-splices-sharp-wake-uncertainty.md) is a different use of the same scalar fold, with its crease schedule a forced binary Pascal mask rather than arbitrary data. This note does not remove the need to use the actual creases from the prime-2 triangle.

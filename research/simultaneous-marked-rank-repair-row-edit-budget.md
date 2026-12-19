# Shared marked rank repairs: one edit per test per row suffices

The [one-test row sparsification](https://github.com/eliottcassidy2000/absolute-shtuka/blob/587930d60843474717dcc5bcb49eb1ffdf9580c9/research/hadamard-smith-cheapest-marked-repair.md) treats one matrix. The [shared projected reservoir](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c0e123e91a57c846ae1ad6f27739915772cd5e78/research/euler-two-projected-reservoirs-joint-rank-law.md) motivates asking a different question: what if the same digit repairs must make several named rank tests pass simultaneously?

Let each free position of a marked board have a set of allowed replacements and a nonnegative cost for its chosen replacement. Fix k tests. In each test, apply rowwise affine projections to named physical rows (a test may ignore some rows); require a specified rank lower bound on the resulting matrix. Assume each physical row appears in at most one test-matrix row per test. There is no nesting assumption. If some set of edits succeeds, there is a subset of these **same edits with the same values** that still succeeds and uses at most k edits in each physical row. More precisely, fix one nonzero witness minor per passing test; a physical row needs at most the number of these minors using it. Thus a cheapest repair, if one exists, has this sparsity too.

## Proof

Given the original successful repair, attach a Boolean variable to each of its edited cells, with 1 applying the chosen edit and 0 keeping the original. Form the product of the chosen nonzero minors. In the variables of one physical row each individual minor has degree at most one by multilinearity and rowwise affinity. The product has degree at most k in each row's variable group, and degree at most the refined minor count for that row. Reduce powers of each variable using X²=X. This preserves all Boolean evaluations and cannot increase any group degree.

A multilinear polynomial with those group degree bounds is determined by its values on Boolean settings with, in each group, at most that group's degree bound ones. Indeed, the coefficient at an admissible monomial support J is the alternating sum of the values at indicator sets I⊆J, by subset inversion. This is valid in all characteristics. If every sparse setting failed some test, the product would vanish on all those settings, so all its coefficients would be zero. But it is nonzero on the original all-ones setting. At least one sparse setting therefore passes every test with the original coordinate values. Dropping edits cannot increase the total cost.

## Sharpness and limits of the one-test optimizer

For one row with k initially zero free coordinates, let test j read the jth coordinate and require rank one. Every repair must change all k coordinates. Thus even coordinate projections with no arithmetic complication attain the k-per-row bound.

For one row and tests reading arbitrary subsets of the free coordinates, rank one means that at least one coordinate in that subset is nonzero. Minimum-cost simultaneous repair in this model is exactly weighted hitting set on those subsets, by selecting the changed positions. The single-test matroid-intersection method therefore does not extend directly. This is a finite rank-repair model; it does not certify simultaneous Frobenius-compatible descent.

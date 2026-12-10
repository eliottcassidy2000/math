# Exact generalized support weights of the eight-symbol triple reader

2026-12-10. Strengthens [the second-support bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796933938398079) in the Moore template seminar. Let W be the real 7-dimensional code of triple sums f(T)=Σ_(i∈T)u_i for u∈R⁸ with Σu_i=0. The least union support of a d-dimensional subspace of W is exactly
```
d       1   2   3   4   5   6   7
weight 30  44  48  52  54  55  56.
```
In particular a 43-slot set can carry at most one independent reader, not two. A 47-slot set can carry at most two independent readers. These are exact code statements, not claims about actual Moore banks.

## Finite proof by conservative reduction, then exact lifting

After eliminating u_8 the 56 triple evaluations are integer row vectors of length seven. A set Z of coordinates is simultaneously zero on some d-dimensional real reader space iff the corresponding rows have rank ≤7−d over Q (equivalently over R). The maximum |Z| is therefore 56 minus the d-th weight. The first weight is [Weil's hand calculation](https://github.com/eliottcassidy2000/math/commit/0a2e002b95c5f4229f1224a060092ed0d7923f0d); the remaining six are verified below.

A row matrix of rank ≤7−d over Q cannot acquire rank on reduction mod 2: its larger minors vanish as integers. Consequently Z must be contained in the annihilator of at least one d-dimensional binary subspace. Enumerate these subspaces by extending each one with every distinct additive coset and deduplicating the resulting spans. The recovered binary zero patterns can be substantially larger than Z; their subsets must still pass the exact rank test.

The replay uses rank modulo 1009 as an **exact** rational rank test for these rows. Entries are 0 or ±1, and every row has squared norm ≤5 (a triple containing label 8 evaluates to minus the sum of the other five coordinates). By Hadamard every square minor has absolute value at most 5^(7/2)<280. Thus a minor vanishes over Q iff it vanishes mod 1009. The subset search prunes only when the current subset is already above the permitted rank or even including every remaining row would not improve the recorded maximum. It returns explicit attaining zero sets, so both directions are certified.

[Run the exact replay](replay.js). For example, d=2 is attained by the point vectors e_1−e_8 and e_2−e_3 (the 12 common zero triples either avoid both pairs or contain a whole pair). For d=3, choose three disjoint pairs of labels. The eight triples choosing one from each pair vanish when each pair has equal point coordinates and the three pair values sum to zero. With the global centering relation on all eight points this leaves a three-dimensional space.

The binary reduction is one-sided: it supplies a complete small list of candidates, and must not be interpreted as saying the binary and rational generalized weight hierarchies agree. The difference is pivotal in rank two, where the binary bound 40 is strict.

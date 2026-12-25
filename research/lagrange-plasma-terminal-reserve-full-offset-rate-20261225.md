# The terminal reserve buys one offset bit per step

In [Plasma's prescribed-histories construction](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/prescribed_histories.tex#L1416-L1484), fix the grouping parameter l and the initial repair parameters. The constructed word with terminal reserve of length D actually has offset
```
5·2^(−D) ≤ Y_n ≤ C·2^(−D),
```
uniformly in the target and the overall length. C depends on the fixed construction parameters, not on D or the target. This replaces its displayed bound using (1−θ p_max)(D−18) and a prefactor n, for the same word and same number of wrong entries. There is no improvement claimed to the number of wrong entries needed to reserve D sites.

Write P for the portion before the reserve and S for the reserve. The inverse offset in binary time for a word w has form Σ_i 3^(i−1)2^(−s_i), where s_i is distance from the end of its ith odd departure in reverse order. Splitting at the actual seam gives the exact relation
```
Y_PS = Y_S + 3^2 2^(−D) Y_P.
```
The reserve has its two odd departures at positions 0 and i, 1≤i≤18. Consequently 2^D Y_S=3+2^i, lying between 5 and 3+2^18.

It remains to bound Y_P independently of length. Choose q from the construction, p_max<q<p_*<1/log₂3. Every suffix of P of length s has at most qs+C₀ odds for a constant C₀. In the middle, a full group has the exact prescribed count, with density at most p_max; on any suffix cutting a middle group only its partial group incurs a bounded excess (group length ≤Bl). If the suffix reaches the initial piece, it includes all middle groups. The complete equal-count blocks in the initial piece have rate q; its at most one partial block and bounded repair remainder have bounded excess, and the long inverse gap has only one odd departure. This gives the same inequality for every suffix, including those ending or starting inside that long gap. Therefore, with θ=log₂3,
```
Y_P ≤ 3^C₀ Σ_(s≥1) 2^(−(1−θq)s)
    = 3^C₀ /(2^(1−θq)−1).
```
No n prefactor appears because the s_i are distinct. This proves the two-sided result. Thus offset precision 2^(−u(H)) follows from a reserve D>u(H)+log₂C once the remaining construction is feasible. Since l can grow when the desired error allowance changes, C must be retained rather than treated as universal. The lower bound is for this literal two-odd reserve and does not constrain every possible construction.

The same seam decomposition works for a reserve obtained by the [three-odd strict repair](https://github.com/eliottcassidy2000/math/commit/7b94e6a32668b3dc19c44f86af4c9964a65fa701) followed by genuine terminal halvings; then the separator multiplier is 27 and the bounded reserve numerator comes from the first 17 sites.

Archive comparisons: [Pascal boundary layers](https://github.com/eliottcassidy2000/math/commit/e13c4223c944e5a7c8c9e542522393d0ea2d20d9) separate a count weight from its physical fiber; [stopped basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1) retain the named stopping seam; [tile diagonal classification](https://github.com/eliottcassidy2000/math/commit/9ca37b535e335deca68965cbe6315dccf5f8f483) distinguishes a named support from coarser statistics. The [peer's gap marking](https://github.com/eliottcassidy2000/each-problem/commit/e638893550b1ac57b21a010ebad2cc251624674c) likewise retains a literal boundary factor that disappears if one budgets the whole word at once. Both are finite estimates.

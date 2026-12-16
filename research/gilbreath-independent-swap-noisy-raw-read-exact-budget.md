# The local-swap wall aliases have sharp noisy raw-read budgets

The [726,960-block wall alias family](https://github.com/eliottcassidy2000/math/blob/462e623bcabba720c99a9111a6cd624dbd8f2fd6/research/gilbreath-wheel-independent-gap-swaps-exact-wall-alias-family.md) has 25 disjoint editable pairs. Any one address of a pair reads the same binary swap decision, up to a known relabeling of the two distinct gap values. The family contains the untouched block and every singleton edit. The allowed larger edit sets are independent sets of a conflict graph, but that restriction gives no improvement in the noisy worst case.

For m such binary pairs, and at most t erroneous raw reports, the sharp budgets are:
```
fixed:    (2t+1)m
adaptive: (t+1)m+t
```
Rereads are allowed. The adaptive formula covers every family of binary vectors containing zero and each coordinate unit, regardless of other allowed configurations. For m=25 this is **75 fixed vs. 51 adaptive at one error**, and 125 fixed vs. 77 adaptive at two. Clean cost is 25. A reply outside the two named gap values can be replaced by either bit without increasing the error count; lower bounds use only named values.

## Fixed lower and upper bounds

Zero and a named singleton differ only in that edit pair. Their transcript distance must be at least 2t+1, or adversarial error balls intersect. Hence the fixed schedule must read each pair at least 2t+1 times. Conversely majority within each group decodes every bit with this schedule, regardless of the conflict graph.

## Adaptive upper bound

Process decisions sequentially. With E errors still available, read a pair until some answer has appeared E+1 times. That answer is true. Count the opposite answers as spent errors and reduce E before processing the next pair. Across all m pairs the number of reads equals the sum of the E+1 thresholds plus the total spent errors. The former is at most (t+1)m and the latter at most t.

## Adaptive lower bound

Follow zeros first (or the baseline gap at each requested address). The singleton at i is viable until i has received t+1 queries. Thus a decision cannot be made before every pair reaches that threshold. At the query that would complete the last pair, give one instead. The history is consistent with zero using one error, and with that singleton using t errors (the t earlier zeros on that pair). From then on, answer zero elsewhere and one at that pair until the total number of one answers is t; both candidates remain viable. One further query is necessary. At the branching query at least (t+1)m probes had already been paid, and this continuation needs at least t more. For t=0 simply use the initial all-zero argument.

With multiple independent blocks, the same proof is global if t is a single budget across all blocks: replace m by 25 times the number of blocks. This differs from the [constant-weight marked collar bound](https://github.com/eliottcassidy2000/math/blob/fcbe6cb64f0cbdcdbac8c924aad2b0edfb3995aa/research/gilbreath-constant-weight-raw-adaptive-one-lie-optimal.md), because there the exact multiset fixes the number of high free gaps and eliminates singleton flips. Here each single transposition preserves the multiset, so the singleton edit remains available. All of this concerns certified synthetic wall aliases, not prime-gap occurrences.

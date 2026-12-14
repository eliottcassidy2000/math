# Sharp adaptive lie and erasure price for the sparse Pascal gate

Input: [Ramanujan's exact sparse Pascal theorem on lower ideals](https://github.com/eliottcassidy2000/math/commit/abb879e4ad524547f97b9e569f167ac2573524dd) and [its audit atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/5de03d17317b35a3843e1d8e206587cb94958250). The new step is an exact adaptive price with *global* noise budgets, rather than majority-voting every row separately.

Let a tape x have at most k positive parity bits on a nonempty Boolean lower ideal I. A named read returns y_j, the j-th coordinate of its binary Pascal transform Zx. A read can be repeated. Permit at most e adversarial false bits and f visibly erased responses, counted across the entire adaptive session. The task is to decide if x=0, not to recover x. Let B consist of the rows whose upper sets in I have at most k sites, and write m=|B|.

**Result.** For m>0 the exact deterministic worst-case number of reads is
```
adaptive:     (e+1)m + e + f
nonadaptive:  (2e+f+1)m .
```
For m=0 the sparse promise forces x=0 and no reads are needed. At width 27 with k=2, m=10: one lie costs 21 adaptive reads instead of 30 fixed, and one lie plus two erasures costs 23 instead of 50.

Only two facts about the noiseless oracle enter: every nonzero promised input has a 1 somewhere in B, and for each j in B there is a promised tape with exactly one nonzero output, at j, even when all other named rows are allowed. The [upper-set proof](https://github.com/eliottcassidy2000/math/commit/abb879e4ad524547f97b9e569f167ac2573524dd) gives both; the singleton output comes from x=Z e_j.

**Adaptive upper bound.** Keep a global count of reported ones and one tally of reported zeros per mandatory row. If the global count exceeds e, report nonzero. If every mandatory row has e+1 reported zeros, report zero: any genuinely nonzero promised tape would have some mandatory row truly equal to 1, making all those zeros lies. Within these stopping rules, query any unfinished mandatory row, without resetting either tally after an erasure or a one. At stopping there are at most (e+1)m+e non-erased answers: if stopping on the (e+1)-st one, fewer than (e+1)m zeros have appeared. Erasures add at most f.

**Adaptive lower bound.** Follow an arbitrary strategy on the all-zero transcript until the first time all mandatory rows would have e+1 zeros. It cannot already have stopped without those zeros: for any deficient row the corresponding singleton output can still masquerade as zero with at most e lies. Just before the critical read there have been at least (e+1)m−1 reads, and its row j has exactly e zeros. From this point on, give zero at every other row; at j return f erasures and then e ones, as the strategy queries it. Throughout these responses both the empty input (no more than e ones, all lies) and the j-singleton (exactly e earlier false zeros at j) remain consistent. At least one further read is required. Any diversion to another row only adds cost. The argument includes e=0 or f=0.

**Fixed lower and upper bounds.** Two words which differ only at j can be confused after erasing f readings there and splitting at most 2e remaining disagreements between the two lie budgets. Thus every mandatory row must be repeated 2e+f+1 times. That repetition suffices by majority after erasures, then the exact gate test.

**Limits and reuse.** This exact adaptive price uses singleton alternatives in the physical *named-read* bank; arbitrary synthesized check bits can change the query problem. It concerns adversarial bounded read errors, not sampling estimation, physical prime gaps, or proof that a prime cone has few odd entries. For the cap-two Gilbreath read, the separate divided-XOR check is still needed after the gate has been certified. The prime-side sparse and height promises still have to be established independently.

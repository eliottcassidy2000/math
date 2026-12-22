# Sharp adaptive one-lie budget for fresh Jordan incidence queries

[Euler's fixed-bank theorem](https://github.com/eliottcassidy2000/math/blob/fb512fb9b2be5723d3913e3a47a681aa1b353f74/research/euler-a000568-fault-tolerant-jordan-incidence-banks.md) requires all n+2 fresh physical reads for one arbitrary wrong answer. Feedback reduces this sharply. Work in the sufficiently-large-dimension regime of the [three-register incidence decoder](https://github.com/eliottcassidy2000/math/blob/6835d79617835b5bac1244fc8953525ff75eb591/research/a000568-order-p-sharp-nonprefix-jordan-incidence-budget.md), with n=p−2 unknown registers (or p−3 with full affine census), n≥1. Each unknown t is decoded by exactly the named reads t,t+1,t+2. We allow at most one arbitrary wrong entire incidence answer and no physical reread.

**The exact worst-case adaptive budget within this read family is**
```
floor(2(n+2)/3)+1.
```
The bound is uniform over all permitted k and partitions at sufficiently large dimension, and sharp in the worst case; particular known cycle data may make the task easier.

## Upper bound: an erasure-optimal bank and one disputed read

Take Euler's one-erasure bank of size b=floor(2(n+2)/3), omitting every third physical index. Every register appears in at least two chosen reads. Decode each answer into its local register tuple; if it cannot be decoded legally, treat that read as bad and use the other tuples, since the one lie is spent. If all repeated register values agree, every register has a truthful occurrence and the answer is already correct.

Otherwise choose a disputed register t. If its three physical reads were all bought, their truthful majority identifies the lying reader (if one vote differs); discard that reader and finish. If only two were bought, their values disagree, so exactly one of those two readers is lying. Query the third physical read for t, which is fresh. It must be truthful, because the earlier disagreement proves the lie was spent. The value it supplies identifies which of the two original readers was wrong. Discard that whole reader and finish using the remaining one or more occurrences of every register.

The key is to adjudicate **one physical reader**, not independently repair its three decoded coordinates. Any contradictions elsewhere disappear after that reader is discarded. Thus at most one further query suffices, even if the lie corrupted all three coordinates of one incidence. For transcripts impossible under the stated fault bound the decoder need not satisfy any correctness requirement.

## Lower bound: the final adaptive query cannot break a one-lie tie

Use the padded baseline partition from the nonprefix theorem. For each t there is an actual alternative partition that changes precisely r_t and agrees on all incidence reads outside t,t+1,t+2, preserving d,k and the affine census when supplied. Follow any deterministic algorithm on the all-truthful baseline transcript. At termination every t must have been read at least twice: if at most one selected read sees it, the one-register alternative could imitate that transcript by spending at most one wrong answer. Euler's exact two-cover bound then forces at least b reads.

Suppose a worst-case budget b were possible, so the baseline path has exactly b reads. Before its final read, the length-(b−1) prefix cannot two-cover every t. Pick one with zero or one reads so far. At that node both baseline and the corresponding one-register alternative remain consistent, with at least one remaining lie for the baseline and at least zero for the alternative. The last query is the same physical choice on the common transcript. Answer with the alternative's truthful value at that query. It is legal for the alternative (which spent at most one lie earlier) and for the baseline (which spends at most one at this last query). Thus the two different partitions cannot be distinguished within b reads. This is a worst-case feedback argument, not just the Hamming distance of the all-truthful path. Randomness cannot give a smaller guaranteed zero-error worst-case budget, by fixing a seed correct on the finite baseline-and-alternative witness family.

For p=11, n=9 gives adaptive budget 8, versus fixed 11; the full affine census gives n=8 and adaptive 7, versus fixed 10. For n=1 and 2 the formula gives three reads, consistent with the small boundary cases.

## One marked erasure alone: exact adaptive cost

With one erasure and no wrong answers, put q=ceil(n/3). The exact adaptive budget is q+1 when n is not divisible by three, and q+2 when n is divisible by three.

Scan from the leftmost unknown register t not yet covered. Read incidence t+2 (covering t,t+1,t+2, clipped at n). If it is erased, read the fresh incidence t+1, covering t and t+1, then continue greedily. This loses at most one successful new-register slot relative to three-wide reads and has at most one erased query. The replacement read has not appeared in an earlier greedy block, and all later greedy choices move past it. Thus at most 1+ceil((n+1)/3) queries suffice, giving the stated upper bound in both residues.

A clean successful transcript must cover each register by the one-register partition swaps, hence needs at least q successful reads. One erased answer imposes q+1 attempts immediately. If n=3q, attaining q successful reads forces a partition of the entire unknown interval into disjoint three-register windows. This cover is unique, with indices 3,6,…,n. If the algorithm's first read lies in this aligned cover, erase it: no q-success cover using fresh remaining reads is possible. If it lies outside the cover, answer it truthfully and erase the next read; a further completion using only q successes would include that off-aligned read and is likewise impossible. For q=1 an off-aligned first read cannot already cover the interval; for q>1 one read never covers n. The same padded baseline/alternative family makes any uncovered register genuinely ambiguous. This proves the sharp lower bound.

Thus in the two examples p=11, n=9 gives the sharp one-erasure cost 5; n=8 with the affine census gives 4. These contrast with the fixed one-erasure costs 7 and 6, and the adaptive one-lie costs 8 and 7.

Archive operations: [minimum-pool cap-30 compatibility and feedback timing](https://github.com/eliottcassidy2000/math/commit/7b1feb113290d4ac45cbfef01adb8641c3d236e0) distinguishes optimal fixed banks from adaptive timing; [rank-probe budgets and minimum nonfixed orbit rank](https://github.com/eliottcassidy2000/math/commit/ebf66cd0b3ff55398006606375700ba507c3322e) motivate counting the independent named witness rather than its aggregate class; [Collatz five-bit budgets and Petersen face faults](https://github.com/eliottcassidy2000/math/blob/8f8b6ec45d26ef7145066e2fe68cf367d3ebb284/research/collatz-five-bit-budgets-and-petersen-face-faults.md) distinguish one physical corruption affecting multiple local coordinates from independent coordinate faults. No claim about arbitrary nonlinear encodings or unmarked tournament counts is made.

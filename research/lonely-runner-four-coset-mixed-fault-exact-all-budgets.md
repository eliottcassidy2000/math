# Exact mixed-fault budgets for the four-coset seam

The [marked tensor seam](https://github.com/eliottcassidy2000/math/blob/60d44134e4eadbbb34c8eaf41988ba412e5c284e/research/lonely-runner-four-coset-tensor-seam-recursion.md) has seven decision and seventeen count signatures, and [the clean physical decoder](https://github.com/eliottcassidy2000/math/blob/b14a5298c6064b0ed5106bb61d9cbcb84e436f8a/research/lonely-runner-four-coset-seam-adaptive-four-probes.md) needs depth four. For t wrong replies and s flagged erasures, with physical rereads allowed, both adaptive optima are **5t+s+4**. Fixed optima are **6D for decision and 8D for counts**, D=2t+s+1. This extends the [concurrent all-error proof](https://github.com/eliottcassidy2000/math/blob/da643a396318deaea597eb49903fad74d5ea1767/research/lonely-runner-four-coset-adaptive-physical-seam-with-one-error.md) to exact arbitrary mixed budgets.

## A reusable exact compiler

Suppose a physical query problem has a clean decision tree of depth d and its possible signatures include an all-zero vector and d nonzero vectors with mutually disjoint supports. Then with rereads its exact adaptive budget is (d+1)t+d+s, for arbitrary finite answer alphabets.

For the upper bound, at a clean-tree node with remaining error budget r, repeat its query until an answer has occurred r+1 times. It is necessarily true; every other answer consumes one wrong report. If k such replies have occurred, this uses r+1+k non-erased reads and leaves r−k errors for the rest. Inducting on remaining clean depth proves at most (d+1)t+d without erasures; ignore up to s flagged erasures. For the lower bound, erase the first s queries and answer zero thereafter. Each disjoint support needs t+1 reads before the all-zero answer can be certified. At the very last such required read, replace zero by the nonzero response for that support's witness vector. It had spent precisely t lies before the replacement, while the zero vector has spent just one. Following that witness's truthful answers therefore preserves both explanations for another t−1 queries, and at least t additional reads are necessary. For t=0 use just the all-zero path. This proves the claimed exact bound, not merely the first few computed budgets.

Here the four disjoint witness supports are {00,22}, {11,33}, {01,23}, {03,12}, available for both tasks. The proof is a useful counterpart to Kleene self-indexing: it compiles an arbitrary clean tree into a robust checker without encoding unrestricted proof search or supposing that the residual state necessarily shrinks on an erroneous reply.

## Every optimal fixed bank, also with per-probe prices

Use lexicographic gain-pair labels 00,01,02,03,11,12,13,22,23,33. An exact fixed decoder needs pairwise Hamming distance at least D in its multiset of reads; erasing s disagreements and splitting the other 2t between two transcripts proves necessity.

* Decision: 02 and 13 each need multiplicity at least D. Each of {00,22}, {11,33}, {01,23}, {03,12} needs total multiplicity at least D. These six disjoint constraints suffice, because within each support block a pair differs on its extra marker or the shared block; across blocks one full shared block already differs. Hence exactly (D+1)^4 optimal multiset banks.
* Counts: 00,02,11,13,22,33 each need multiplicity at least D (each is the sole difference of some pair). Each of {01,23}, {03,12} needs total multiplicity at least D. These disjoint constraints suffice by the same block partition, giving (D+1)^2 optimal multiset banks.
* With arbitrary positive probe prices the same constraints give the exact fixed minimum: take D copies of every singleton and D copies of a cheapest member of each required pair. Without rereads a distance-one pair prevents even a single flagged erasure.

One finite check also reveals a change in optimal first probes. For clean counting, only the four equal-gain cells 00,11,22,33 can start an optimal depth-four tree. With one or two wrong replies, four additional starts 01,03,12,23 become optimal, but 02 and 13 still cannot start. These are exact minimax checks for t=1,2, not an all-t claim about first probes. A replay keeps a bit mask of signatures at each exact error count. After seeing value v at coordinate j, the new count-i mask is the old count-i mask intersected with the fiber of v, OR the old count-(i−1) mask outside that fiber. Recursion decreases the remaining number of polls, not the number of live signatures.

This result concerns the fixed four-coset seam, not the unbounded speed search or general Lonely Runner.

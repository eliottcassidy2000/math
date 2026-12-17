# The sharp one-fault physical audit for unequal parity components

The [equal-clique Gilbreath theorem](https://github.com/eliottcassidy2000/math/blob/67efb9a6d1cc4d37845b8cd150b2d7c178cce5b0/research/gilbreath-parity-trace-global-adaptive-one-fault-optimum.md) gives P+s−1 for equal confusion classes, even when their class parities are coupled. In a different, independent-block model (unequally shortened parity traces, separately calibrated parts, or the [conditional live-prime parity graph](https://github.com/eliottcassidy2000/abstract-structures/blob/54b5f2f35b01184c4487f25f9202129d40626f99/concepts/exact-vs-noisy-traces/gilbreath-two-reflected-defects-and-chowla-dual-parity-components.md)), unequal class sizes admit a genuinely smaller adaptive budget than reading the full period first.

## Exact statement

The carrier is a direct product of independent binary even-parity blocks of sizes at least two and independent single free bits. Known odd rather than even parity in a block is equivalent after flipping one known coordinate convention. Known singleton coordinates are omitted. A physical report reads one coordinate and can be repeated. At most one reply is wrong.

Let D be the total dimension, a size-s parity block contributing s−1 and a free bit contributing one. Give each parity block effective size s and each free bit effective size 2. Sort these effective sizes in descending order s_1,…,s_c. For a nonempty bank the exact global adaptive worst-case budget is

    D + max_(1≤j≤c)(s_j+j−1).

For equal parity sizes and no free bits this is P+s−1, where P is the number of coordinates. For g free bits alone it is 2g+1. For parity blocks (4,2,2), the optimum is **9** rather than the **11** reports needed by full-word-first readout. In the conditioned read-two random prime model, grounded components with no parity constraint simply supply free rows; all statements are about auditing the observed signs, not predicting deterministic Liouville signs.

## Upper bound: process larger blocks first

For a parity block, read it once. A matching parity makes that block honest, since a single flip changes parity. If it fails, the error is spent, and at most s−1 clean rereads identify the wrong coordinate. For a free bit, read it twice, and use one further read if they disagree. Completing any honest block costs its dimension plus one; completing the fault block costs its dimension plus its effective size. After the fault block, only dimension-many clean reads are needed in each remaining block: read all but one in a parity block or read a free bit once. Thus a first fault in block j costs at most D+s_j+j−1. No fault costs D+c, which is no larger than that maximum since s_c≥2.

## Lower bound: milestones on the honest transcript

Follow a no-error all-zero transcript. Let a parity-block milestone be its last fresh read if all phases are ever read. Otherwise at most one coordinate can be omitted, and every other phase in that block must be read at least twice: a weight-two codeword on a pair must not be compatible with the all-zero transcript after at most one physical error. For such an omitted block the milestone is the last **second** read of its nonomitted phases. A free bit also has a milestone, its second read, or the all-zero transcript could mask its toggle.

Order blocks by these milestones, not by where the strategy first reads them. Consider block j and flip its milestone reply from 0 to 1. At that point all earlier replies are zero. After the flip, all of the candidate worlds used below have spent their lie. Consequently in any other block of dimension d_i with a_i distinct reads in the prefix, later correct queries need at least d_i−min(a_i,d_i) reads. For example on a parity block this is exactly the residual binary-code dimension. This accounting holds even when the questions interleave: fixing the other blocks independently leaves an affine product, and candidate identification on the indicated branch needs its remaining coordinate rank.

* For a fully read parity block of size s, let R be its repeats before the milestone. Among its candidates are the zero word (lie just made) and the pair of the milestone coordinate with any other coordinate read exactly once (lie on that other coordinate). At most R coordinates were read more than once. Each further physical query within the block distinguishes at most one candidate, hence it costs at least s−R−1 reads if this is positive. Together with the s+R already spent this charges at least d_j+s.
* For an omitted parity block of size s, at least 2(s−1) reads have occurred in that block. The zero word and the pair of the milestone coordinate with the omitted coordinate both explain the flipped transcript (the latter's lie was the first read of the milestone coordinate). It takes at least one further coordinate query in that block, charging d_j+s.
* For a free bit, the same two-world argument with two disagreeing reads gives a charge of three, i.e. d_j+2.

Every earlier milestone block has spent at least one more than its dimension rank credit: a fully read parity block used its redundant coordinate; an omitted one or a free bit already used a repeat. Other blocks cost at least their dimensions after counting the residual reads. Thus flipping the j-th milestone forces total cost at least D+s'_j+j−1 for the honest-path order s'. The adversary can pick any j. An adjacent swap that puts a larger effective size earlier never increases the maximum of size plus rank, so descending order gives the stated lower bound.

The lower-bound resources add: on the spent-lie branch, choose the answer that removes at most one surviving special-block candidate whenever that block is queried, while still following a realizable residual affine branch in other blocks. A coordinate query cannot reduce both resources.

## Erasures and fixed banks

If e additional reports can be erased with their locations known, the exact adaptive one-lie budget increases by e: immediately retry any erasure for the upper bound, or erase the first e physical queries before the strategy sees any usable data for the lower bound.

For a **fixed** bank with t wrong replies and e known erasures, set h=2t+e+1. Each free coordinate needs h copies. For each parity block, the two smallest multiplicities must sum to at least h (weight-two codewords give necessity and sufficiency). If h is even the minimum is sh/2. If h is odd the minimum is s(h+1)/2−1 (one multiplicity (h−1)/2, the rest (h+1)/2). For an odd threshold the minimum-coordinate argument also covers size two. These fixed formulas do not assume uncoupled errors; all errors and erasures may be concentrated in one block.

## Exact check and scope

A direct minimax replay with bitsets of candidates with unspent and spent lies agreed at the optimum and one below for eleven small carriers: (2), (2,2), (3,2), (4,2), (4,3), (3,2,2), (4,2,2), three free bits, and parity carriers (3)+two free, (5)+one free, (4,2)+one free. For coordinate mask M, the zero branch takes (A∩Mᶜ, (B∩Mᶜ)∪(A∩M)); exchange M and Mᶜ for the other branch. Stop when the union has at most one candidate.

A ragged neutral Gilbreath trace with **externally known component parities** fits this theorem if the surviving phases have no further cross-component constraints. A general coupled trace need not have this direct-product structure. Also, a parity on corrupted reads is not a fresh parity probe, and neither physical audit establishes that an actual prime seam stays binary. The distinction follows the atlas's [exact versus noisy traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md), the [separate grounded combined-query model](https://github.com/eliottcassidy2000/abstract-structures/blob/3d3c1f292fff7ace967b306f16c846756c0287df/concepts/exact-vs-noisy-traces/grounded-parity-components-exact-one-error-audit.md), and the [marked two-cost reserve law](https://github.com/eliottcassidy2000/abstract-structures/blob/13fc86c0224e4f6c921d27fbd26a3bba76d304ca/abstract-concepts/gilbreath-pascal-reserve-pair-law-all-horizons.md): independence can be used for block accounting only after checking the retained boundary data.

For a literal trace example, start from the linked width-14 code with four classes of four and all class parities equal. Externally fix their common parity to zero; externally fix all coordinates of the last class, and two coordinates each of classes two and three, to zero. What remains is exactly the independent (4,2,2) audit. The nine-read calculation does not include obtaining those external marks, and does not lower the 19-read unconditioned optimum.

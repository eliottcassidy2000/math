# The peak-repair anchors under one wrong report

[Hadamard's one-bit anchor](https://github.com/eliottcassidy2000/math/blob/3b3f2f5fc40b201880cd3b6eaffc4b6265edbebc/research/hadamard-gilbreath-peak-width-one-indexed-anchor.js) identifies the observed prime at rank 968,185 in the 2,909 wheel. Here the task is stronger: identify **whichever allowed candidate is present**, with at most one wrong reply to a fixed bank of parity-of-digit checks on that one indexed integer. This is not a guarantee that the wrong mod-8 branch is cheap to fold, or protection against a corrupted rank or a faulty underlying integer shared by all reports.

From the two forced raw endpoints at ranks 967,754 and 968,226, the ranked mod-4 tape and cutoff give these exact possible anchors:
```
968185: 14957573, 14957581, 14957633, 14957653
968191: 14957729, 14957737, 14957741, 14957801, 14957809, 14957821
```
All varying bits are in positions 2,3,4,6, counted from zero. Compute the sets by a forward earliest placement and backward latest placement, then keep values between the two bounds with the requested mod-4 ending. All these candidates extend on both sides, by splicing the earliest prefix and latest suffix. The actual values are 14,957,633 and 14,957,809 respectively. At each rank two different candidates differ in just two ordinary bits, so no bank of distinct individual bit positions can correct one erroneous report, even if it reads the entire integer.

For parity-of-digit checks, the **exact fixed budgets are five and six replies**, respectively. Necessity follows by packing radius-one binary answer balls: four balls of size five do not fit in 16 transcripts, and six balls of size six do not fit in 32. For sufficiency, specify each check by the ordinary integer mask of its included digits:
```
968185: [12,20,24,64,76]
968191: [4,8,12,64,68,72]
```
The output words in candidate order, written relative to the actual answer vector (a common XOR does not change distance), are
```
968185: 11010 01111 00000 10101
968191: 000111 011110 110100 011001 000000 110011
```
In both cases the minimum distance is at least three, so radius-one decoding is unique. In the second case bit 4 can be discarded; bits 2,3,6 separate the six candidates, and reading them together with their three pair XORs gives distance three. The first bank is also verified directly by its four transcripts.

If no query mask may repeat and only those four varying raw coordinates can be used, the same displayed banks also minimize total digit incidences at the minimum read lengths: **10** incidences at rank 968,185 (two optimal banks), **9** at rank 968,191 (one optimal bank). Exhaust the 3,003 five-subsets or 5,005 six-subsets of the fifteen nonempty masks, keep those with every pair distance at least three, and minimize the sum of mask weights. This incidence claim is confined to the specified nonrepeating varying-coordinate model. The reply-count lower bound needs no linearity assumption, only a fixed binary answer bank.

The [one-error prime-ending bank](https://github.com/eliottcassidy2000/math/blob/bbae38ba47bb4132ee5f6eca0db8f7616ae08ebc/research/heraclitus-gilbreath-cap-two-decimated-ending-silence-distance.md) addresses a different physical fault. The [shared-height Hamming bank](https://github.com/eliottcassidy2000/math/blob/a674ff86728afab4bd9c6a983f814511cf2de3bc/research/euler-gilbreath-nested-shell-hybrid-fault-read-budget.md) has the same answer-distance logic but need not distinguish the particular prime candidates. The [both-answers peak check](https://github.com/eliottcassidy2000/math/blob/8c2d8b6e36394b41125b0450f5e1b5c0f7ca10aa/research/gilbreath-peak-bit-knowing-both-answers.md) shows why a correct anchor decoder is not a promise that every admissible anchor has the same downstream width.

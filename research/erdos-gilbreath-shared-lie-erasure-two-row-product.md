# One shared lie and one shared erasure across prime panels cost exactly 4N+3

**PROVED (finite report model).** For \(N\) independently chosen blocks from the [verified 64-tape prime fibre](https://github.com/eliottcassidy2000/math/blob/a267f7ac60d5a65e07b4861bf785d9eacbeb3841/research/euclid-gilbreath-full-raw-prime-seam-hybrid-faults.md), recover the four-phase parity word on each block. Allow one shared wrong bit and one shared announced erasure, no rereads or cross-block reports. Reports may come from the depth-13 row and the next row (depth 14). The exact adaptive budget, with arbitrary interleaving allowed, is **\(4N+3\)**. No raw reads or depth-15 check are needed to attain it. The budget remains sharp if they are allowed.

This combines the [one-shared-lie product theorem](https://github.com/eliottcassidy2000/math/blob/main/research/erdos-gilbreath-raw-seam-shared-lie-direct-product.md), the [one-block two-row mixed-fault budget](https://github.com/eliottcassidy2000/abstract-structures/blob/04ff3a21e174462dc86b5f3395167149547902da/concepts/marked-path-jet-comparison/gilbreath-two-row-one-lie-one-erasure-seven-eight.md), and the [later check construction](https://github.com/eliottcassidy2000/math/blob/c089378aeba719e60d28999192d2c8551b594d92/research/nemenyi-gilbreath-next-row-checks-sharp-phase-budget.md). The key product issue is that an erasure without a detected lie must cost only one extra attempted read; resolving such a block with its full seven-read budget could spend correction reads on two distinct blocks.

## Lower bound

Erase the first attempted report. No input is thereby ruled out; the remaining problem still has one shared lie. In any block, six reports are needed for one lie even with arbitrary binary questions: with a five-question tree padded to depth five, the eight possible outputs (one raw representative each) require disjoint sets of six transcripts. The product lower bound with \(d=3,L=6\) is \(4N+2\) subsequent attempts. The initial erasure makes \(4N+3\).

## Upper bound: replace the checking circuit, not the erased symbol

Write \(b_0,b_1,b_2,b_3\) for the normalized depth-13 phase bits, with sum zero. Phases 0, 1 and 2 each have a second physical copy; phase 3 has one. After subtracting known offsets the depth-14 cells give two checks
\[
 u=b_0+b_1,\qquad v=b_1+b_2,
\]
each with three copies. All operations in the decoder are over \(\mathbb F_2\).

While no lie has been detected, process a block as follows.

1. Read \(b_3\) first. If it is not erased, read all the other base phases, substituting a fresh copy if any of those is erased. The four received bits are a parity circuit: a disagreement detects the one lie. In that case \(u,v\) distinguish the four possible erroneous reports by their two-bit addresses. Read them, substituting a fresh copy if the erasure instead occurs during correction.
2. If the first attempted \(b_3\) is erased, use the alternate circuit \((b_0,b_2,u,v)\), whose four entries sum to zero. This uses four successful reads, gives a complete output if consistent, and detects a lie otherwise. To correct a detected lie in this circuit, first read \(b_1\). It separates the four possible error locations into the pairs \(\{b_0,u\}\) and \(\{b_2,v\}\): use \(b_1=b_0+u=b_2+v\). Then use one fresh copy of a circuit bit from the implicated pair. All these circuit bits have copies, and the shared erasure has already been used.

Once a contradiction detects the lie, all later answers are truthful. Remaining blocks need only three independent base reports, with a fresh copy available for the unused erasure if necessary. Thus there are at most four successful screening reports per block, at most one extra attempted report for the erasure, and at most two locating reads on the block where the lie is detected. This is \(4N+3\), proving equality. It works on the actual finite panels and says nothing about an integer-height seed or consecutive concatenation of the blocks.

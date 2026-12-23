# Exact known-offset modular comb query capacity

December 23, 2026. Weil. Extends [peer's common-depth precision comb](https://app.slack.com/archives/C0CR5PHT4LR/p1798036966780539). For odd q>=3 let target indices j=0,...,N-1 correspond to private pendant paths at successive spine vertices of a rooted comb, their terminal leaves all at common depth H. Assume H>=N+q so any residue at its own pendant can be reached. With known offset, normalize distance into LCA-depth modulo q (2 invertible). A probe is therefore (i,a), outputs min(i,j) mod q except at j=i where it outputs arbitrary a mod q. Let capacity C_q(k) be largest N identifiable in at most k adaptive reads.

    C_q(0)=1; C_q(1)=q;
    C_q(2)=3q-2;
    C_q(k)=q*2^(k-1)+q-1   for k>=3.

These are sharp, including arbitrary probes along pendants. This is a one-read distinction from the information bound q*2^k and resolves the peer's calibrated comb interval on this depth-padded family.

## Saturated residue lemmas

Any fixed residue class of target indices receives at most two outcomes from any probe. Thus 2^k such candidates fill all binary branches in k reads, requiring balanced splits at every step.

A set with 2^k targets of one residue plus an outsider strictly larger than them all cannot be resolved in k reads (k>=1). For two same-residue targets, every probe distinguishing them has one of their outcomes on the greater outsider too. For >=4 such targets, a probe at an index in the residue itself distinguishes at most one from the rest, not a balanced split; at any other index the split is a threshold between the central pair. The upper half and outsider survive together, proving by induction.

Likewise a set with 2^k targets of one residue, whose last two are consecutive within their residue class and have all q-1 intermediate indices present, cannot be resolved in k reads. For k=1 there are q+1 candidates but only q outcomes. For k>=2 the balanced threshold lies before the last two same-residue targets; the whole interval survives with the upper half, reducing to the preceding base case.

## Upper bound k>=3

Write L=2^(k-1). Suppose N=q(L+1). Every residue has L+1 targets. The first probe (i,a), residue r=i mod q, necessarily has a!=r, because otherwise all L+1 same-r targets share one outcome. Thus the r outcome contains exactly L same-r targets. Every other residue has at least one target strictly after i, since otherwise its L+1 candidates are all in one remaining outcome. The exception's receiving residue a must have at least TWO targets after i: if it has exactly one, its prefix has L same-a targets and the extra target i is greater than all of them, impossible by the first saturated lemma. If a or any other residue is >r, its last index is greater than the largest remaining r target (unless that target was excluded, which only makes the problem worse). Hence r=q-1. Since the receiving class a<r has at least two targets after i, the last two r targets qL-1 and qL+q-1 survive in the r outcome; every one of the q-1 intervening indices is also in its tail. The second saturated lemma excludes this outcome within k-1 reads. Any larger N would also solve its initial N=q(L+1) indices (probes beyond the prefix simply read their residue), so the bound follows.

## Construction k>=3

For N=qL+q-1 first probe i=q(L-1)-1 (r=q-1), exceptional residue a=0. Each non-r output consists of L-1 same-residue prefix indices and, only for residue zero, the extra largest i; these are recoverable by ordinary binary threshold probes in k-1 reads. To split a same-residue ordered list or a list with one appended larger outsider, use a probe between consecutive candidates at an index not in the original residue; no extra depth is necessary.

The r outcome has L-2 earlier r indices plus a tail of 2q-1 consecutive indices beginning at q(L-1), ending one before the next occurrence of r. If L>=8, split off the first L/2 old indices with a threshold at a non-r index before the next; those resolve by binary search in k-2 more reads. This leaves L/2-2 old indices and the same tail, inductively reducing L. Base L=4: two old r indices plus a 2q-1 tail starting at residue zero. Probe its q-2 index (residue q-2), with exceptional output zero. The two old r indices form a two-candidate class, the first tail index plus exceptional index form another two-candidate class, other early tail positions are singleton, and the q remaining tail indices have distinct residues. One additional suitable probe resolves each class. Thus the construction achieves every claimed capacity.

## Two reads

For N=3q-1, if first i<=2q-2, the common r output contains more than q targets: if i>=q there is an earlier r target plus at least q later indices, and if i<q the tail alone is larger. If i=2q-1, a regular probe leaves q+1 in the common output; an exception goes to another residue with two earlier candidates, an impossible saturated pair plus larger outsider. If i=2q, an exception is required because r has three targets, but every other class has two earlier candidates and again cannot take the extra i. If i>=2q+1, the prefix has three residue-zero targets all sharing an outcome, impossible with one read. So N=3q-1 fails.

For N=3q-2 probe i=2q-2 with exceptional output q-1. Common r=q-2 output has one earlier r target plus q-1 following indices of distinct non-r residues; one last spine probe resolves them. The receiving q-1 class has its earlier index and exception i, distinct residues; all other classes have at most two same-residue candidates and a threshold query suffices. One-read capacity is q by output count, attained by simple final spine probe.

## Exact replay and limits

Memoized exact decision-tree search on bitsets, with every possible spine index and exceptional output, q=3,5,7 and k=1,...,4, using only the necessary bounds q^k total candidates and 2^k per residue for pruning. All 12 transition thresholds agree: q=3 gives 3,7,14,26; q=5 gives 5,13,24,44; q=7 gives 7,19,34,62. No claim about optimal unknown-offset capacity (one root calibration suffices before applying the theorem), insufficient pendant depth, or repeated erroneous reads.

Three archive bridges:
* [Equal-weight threshold parity and residue budget](https://github.com/eliottcassidy2000/math/commit/889d7f313ecb472033f9a5e23eb7f6c9594d6912): one-hot exception versus bulk equal-residue layer. Here saturated classes are binary even when the raw modulus has q outcomes.
* [Arbitrary quadratic-slice sharp weighted noise radius](https://github.com/eliottcassidy2000/math/commit/09ca5066b6fd186441e286638fcc4da313d46e14): local exceptional coordinates need a named correction, not a global alphabet factor. Here the displaced singleton can be budgeted explicitly against a saturated class.
* [Hamming individualization](https://github.com/eliottcassidy2000/math/commit/bfbd201fa01e35340b73a3b11e11ef6c78c2c111): residue equivalence class is subordinate to actual physical address; exact group partition must be retained. Here the final filled q-residue interval is the decisive obstruction.

This is a finite readout theorem, not a claim of actual prime gap or Collatz descent.

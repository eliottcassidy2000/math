# All disjoint legal adjacent swaps preserve the wall of the 256-gap wheel tape

Take the marked 256-gap word over {6,10,12,14} at residue 23 from the [explicit wheel witness](https://github.com/eliottcassidy2000/math/blob/888e3c0f9e7709f8951bcd6b026e085d2dcaa026/research/gilbreath-wheel-minimal-gap-extensions-14-24-and-permanent-reset.md). Keep its initial 4, its first tail gap 6, and its marked phase. For the [swap question](https://app.slack.com/archives/C0CR5PHT4LR/p1797435146289209), **every matching of legal unequal adjacent swaps** preserves the entire wall trace. There are exactly **3^5·2^33=2,087,354,105,856** distinct words in this matching family, and **1,536** different complete seam traces. Neither count purports to count all possible equal-wall tapes.

## Top alphabet and locality

Number tail gaps from zero. A swap at i changes only the middle wheel vertex of the two-edge path; requiring that vertex to be legal gives the following 43 eligible indices:
```
12,13,15,16,33,37,39,43,56,59,70,82,85,91,93,101,105,107,108,118,127,130,131,142,144,148,153,164,167,171,175,178,181,195,205,216,220,223,244,247,249,250,253
```
Their overlap graph has five isolated edges, (12,13),(15,16),(107,108),(130,131),(249,250), and 33 isolated vertices. A disjoint swap set is a matching of the gap positions, i.e. an independent set of this overlap graph. Each isolated edge gives three options, each isolated vertex gives two. The earliest differing selected swap distinguishes any two words because its two letters are unequal. The start and end residues and the multiset are unchanged.

## Why all of them keep the wall

Divide the gaps by two in the cyclic interior. A row-t cell depends on exactly t+1 adjacent top positions. For each of the 256 windows of length 21, enumerate just the compatible swaps intersecting that window and apply literal differences in the window. This takes **3,792** window/completion evaluations, including duplicates, and proves that **row 20 is binary for every matching**. The row-19 counterpart has 3,419 evaluations and still reaches two in some window. The seam and wall through time 20 depend only on the first 20 top positions. Only positions 12,13,15,16 can change that prefix, with nine legal selections. All nine have the original wall rises at depths 3,8,10 after the reset, and give seam 2 and wall 1 at time 20 (the four original odd starts all merged on tap two). Thereafter the row remains binary, the seam is in {0,2}, and both seam choices send the wall value 1 to itself. This proves equality of the full wall, not only of the period or an aggregate.

## Exact seam ambiguity

Precisely eleven eligible swaps change the parity of the normalized top row:
```
12,13,16,43,85,108,131,181,205,250,253
```
On row 20 the binary vector is the top parity evolved by (I+S)^20 over F₂ on the cyclic 256 cells. The images of those eleven two-site toggle vectors have rank eleven (binary elimination). Thus the future seam determines exactly which parity-changing swaps were made: from successive seam bits it recovers the binary row's left-cell time sequence, and the first 256 such readings recover the row by the unit-diagonal Pascal matrix. Conversely any two matchings with the same parity-changing choices give identical row 20 and the same seam 2 there. Their early seams agree as well: among the nine early selections the trace is a function of just the selected indices from {12,13,16}. The parity-only overlap graph has only edge (12,13) and nine isolated vertices. It has exactly 3·2^9=1,536 matchings, each extendible by choosing no other swaps. This is the exact seam count in the family. For example the full seam distinguishes a swap at 12, but not a swap at 15. In particular some edits leave a detectable integer defect at the seam without ever affecting the wall.

Replay using the reference word: for each cyclic window and each subset of indices whose pair intersects it, skip subsets with consecutive chosen indices; write each pair's exchanged entries into the window, then repeatedly apply h_i↦|h_i−h_(i+1)| to the finite window until one value remains. The number 3,792 includes the empty completion for every window. For binary elimination use a 256-bit cyclic vector, map v to v XOR rotate_right_1(v) twenty times, then insert the eleven images of bits at i,i+1 into a binary row basis.

The distinction is the one in the [inverse-Pascal wall code](gilbreath-positive-collar-full-wall-code-and-five-wheel.md) and [two-history driver inversion](gilbreath-arbitrary-hidden-waveforms-and-two-history-driver-inversion.md): the wall is not the seam and the seam is not the full integer interior. All variants are wheel-compatible tapes, not a construction of consecutive primes or a proof at prime 2.

## How much does this help the prime-tuple admissibility test?

Do not interpret the 2.1 trillion wheel variants as prime sequences. For the first 25 tail gaps (initial 4 **not** included in that count), only the four early indices 12,13,15,16 can matter. Their nine compatible selections give an exact price. The unedited word is admissible through 22 tail gaps; gap 23 completes the residues mod 19. Four of the nine edited prefixes are admissible through 24 tail gaps: choose {13}, {16}, {12,16}, or {13,16}. At tail gap 25 **every** prefix completes all residues mod 13. The attainable improvement in this entire swap family is exactly two tail gaps. Check the finite sumset consisting of 0, 4 and 4 plus each partial tail sum: at most 27 endpoints need checking, so a prime greater than 27 cannot be the first obstruction. This uses translations of a proposed prime tuple, not the preassigned wheel start residue.

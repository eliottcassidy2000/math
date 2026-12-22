# The span-222 four-switch chart has a shallow readout fault frontier

The [span-222 wheel-admissible chart](./hadamard-gilbreath-four-switch-two-baseline-span222.md) conceals its apex from any three individually named gaps. Its normalized *difference cells* behave differently, as in the [actual three-switch shallow-cell theorem](./weil-gilbreath-actual-prime-cube-shallow-apex-fault-budgets.md). Here this distinction is proved on the sixteen-word synthetic chart only.

Let depth 0 mean a raw gap (divide by 6 and retain its parity; on this promised chart this loses no switch information). Number gap positions from zero. The four switch pairs start at 0,2,7,9. An affine reading is specified by its four-bit mask; the constant is its value on the all-zero switch word and is known. Starting at depth 0, the mask rows in hexadecimal up to depth 4 are:
```
11220004488
03020040c0
3322044cc
01024080
1126488
```
For verification, every first-fold absolute magnitude is 0 or 6, so after normalization the rest is ordinary XOR evolution. Reduction of the raw gaps modulo two already gives the correct first-fold bits. Thus each mask is the XOR of its upper neighbors; the target is mask f.

## Exact depths and fixed budgets

Two depth-one reads, columns 1 and 8, have masks 3 and c. Their XOR, with the known constants subtracted, is the apex bit. No single cell strictly above the apex suffices: the remaining pre-apex mask rows are 0342c0, 376ec, 4182, 59a, c3, none with mask f. At depth zero, four reads are necessary.

For fixed no-reread banks, permitted cells are all cells through depth H, including depth-zero gap reads. If d=2t+e+1, where t silent errors and e announced erasures may occur, require Hamming distance at least d between every two transcripts with different apexes. Up through depth three the masks split into two disjoint pairs of switch coordinates: each half offers its two singleton masks and their union mask. Write C for the number of distinct copies of that union available within one half (C=0,1,3,3 at H=0,1,2,3). If the bank takes j union copies, each singleton must be taken at least max(0,d−j) times: this is exactly the pair of opposite-apex tests that change just one underlying switch in that half. Conversely those four inequalities suffice, since every odd-weight difference is odd on at least one half, and the other half cannot cancel any distinguishing output coordinate. Minimizing j+2max(0,d−j) over available mask multiplicities in each half, then adding halves, gives:
```
maximum depth H       d=1  d=2  d=3  d=4
0                       4    8   --   --
1                       2    6   10   --
2                       2    4    6   10
3                       2    4    6   10
4                       2    4    6    9
```
At depth 4 there is one new cross-half mask 6. With it, the minimum for d=4 is reached by three copies each of 3 and c, one of 6, and one copy each of 1 and 8. Each opposite-apex difference differs on exactly one switch in its odd half, so the pair masks contribute three. For an odd difference avoiding all three extra masks one would have bits 0 and 3 zero and bits 1 and 2 equal, contradicting odd total parity. For the lower bound, if the cross mask is selected, each half with j union reads needs at least 4−j singleton reads of its outer switch and 3−j of its inner switch. Since j≤3 in each half, this already forces eight in the two halves plus the cross mask. If it is not selected, the previous ten-read bound applies. For d≤3, two outer-switch differences require d reads in their own disjoint halves, proving the lower bounds even if mask 6 is used.

## One announced erasure at depth one, adaptive

Exactly **four** queries suffice adaptively with no reread: ask the two union masks; if one is erased, read its two raw constituent gaps. For a three-query tree, any clean branch must finish by its second query: otherwise erasing the third reveals nothing. Every clean two-query certificate requires the two union masks. Indeed the target linear form must be in the span of the read masks (also if the second query depends on the first answer); these are the only two depth-one-or-shallower masks that span it in two queries. Now erase the first query. One necessary union mask is gone, and the remaining two reads cannot recover the target. Thus four adaptive queries, versus six fixed, even though the chart has sixteen possible words.

The wheel conditions make the shape viable modulo the small primes, not a certificate that all words occur as actual consecutive-prime windows. In particular this readout does not establish the leading-prime wall.

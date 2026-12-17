# The shifted Mondrian read bank directly from the four-edge path

This gives a search-free explanation of the [sharp shifted-chart read counts](https://github.com/eliottcassidy2000/math/blob/ca8c38607f55908adc0bda7a26bb2628f04a8465/research/mondrian-24-shifted-chart-and-unknown-scale-sharp-reads.md) except for its adaptive one-error count. The four moved coordinates in left-to-right order are (2048,3456,5040,6888). A suffix of length k moves; k=0 is the reference. The size of the shift d is unknown and positive. The four-edge path is the order 0,1,2,3,4 in which those suffixes are added.

For each tile its width change is d times the signed cut of its two vertical endpoints. Touching one moved endpoint gives a suffix threshold. Touching two adjacent moved endpoints gives a singleton: only the stage at which exactly the right endpoint has moved. Thus the nonconstant width-report supports on the path are

| Support in chart index k | Tile labels |
|---|---|
| {1,2,3,4} | 9, 11, 13 |
| {2,3,4} | 7 |
| {3,4} | 5 |
| {1} | 8 |
| {2} | 6 |
| {3} | 4 |
| {4} | 2, 3 |

The sign is fixed by the tile, so comparing nonzero supports is enough to distinguish chart labels, and any genuine nonzero report reveals the magnitude. This is an actual suffix-cut encoding, not an enumeration of contact charts.

**Clean fixed (4).** Use singleton labels {2,4,6,8}. To prove three impossible, compare k=0 and 1: a bank must contain either one global suffix query {1,2,3,4}, or the singleton {1}. In either case there is a set of four labels left with the same answer. Two binary tests can separate four labels only if each is balanced and their partitions differ there. On either four-label set, the only balanced test is {3,4}. Thus a fourth read is necessary.

**Clean adaptive (3).** Read {2,3,4} through tile 7 first. On a zero, use tile 8 to distinguish 0 from 1. On a nonzero, use tile 5 to distinguish 2 from {3,4}, then tile 2 if needed. A binary tree of depth two cannot distinguish five charts even with d supplied, so this is sharp.

**One flagged erasure (5 fixed, 4 adaptive).** Add a global suffix tile to the four singleton reads. Any erasure either removes it or leaves one unknown singleton, whose value is decided by the global read together with the others. Fewer fixed reads cannot work after erasing one. For feedback, if the first query is erased, all five charts still need three clean reads; if a later query is erased in the displayed tree, use the corresponding replacement: tile 7 can be replaced by the combination of tiles 5 and 6, tile 8 by a global suffix tile, tile 5 (in {2,3,4}) by tile 6, and tile 2 (in {3,4}) by tile 3. In the first-erased case the replacement tree reads 5 first: if nonzero split 3/4 using 2; otherwise split 0/1/2 with 8 and 6. At chart 0 the shift is absent, not an extra parameter.

**One wrong report (9 fixed).** Adjacent path comparisons require three read labels each. For transitions 1→2, 2→3 and 3→4 the only labels changing are {6,7,8}, {4,5,6}, and {2,3,4}. This forces all seven labels 2 through 8. Transition 0→1 needs tile 8 plus at least two of {9,11,13}. This gives exactly three optimal nine-read banks. Their supports for k=0,1,2,3,4 are the empty set, {8} plus both global reads, {6,7} plus both, {4,5,7} plus both, and {2,3,5,7} plus both. Every pair has symmetric difference ≥3, and each nonzero chart has at least three reports revealing d. So the same distance bound also separates distinct magnitudes. Adaptively the earlier exact minimax result gives seven, for a distinct-physical-label model.

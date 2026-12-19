# The exact repair cost of a prescribed Ferrers hole

Start with the lower staircase of comparisons (i,j), j≤i, on n named rows and columns. Force one comparison (i,j) to be absent, at depth d=i−j≥0. An edit either deletes a remaining comparison or adds a chord above the staircase; the marked hole cannot be filled. The goal is for every attainable nonempty positive mask to leave independent free height bits, in the sense of the [Gilbreath integer-height comparison model](https://github.com/eliottcassidy2000/math/blob/a4105c31a571cff4d7689d527ddbee10c4821418/research/riemann-gilbreath-ferrers-two-hole-obstruction.md).

**The minimum is d additional edits.** Exactly d+1 deletion-only repairs attain it. If chords are permitted, exactly 2d+1 repairs attain it, and each new optimum has just one chord, one step above the diagonal. The total distance from the original staircase, counting the forced hole, is d+1 in either model.

## Proof

A nonempty positive mask fixes its endpoints to 1 and fixes all their neighbors outside those endpoints to 0. A surviving comparison between two free bits exists for some such mask iff the board contains an induced matching of two edges: take one edge as the positive mask, and the other survives. Equivalently, row neighborhoods must form a chain under inclusion; two incomparable rows give the two singleton differences of a two-by-two matching.

For j≤r<i, the two rows r,i and columns j,r+1 give exactly such a matching once (i,j) is forced out. To kill this particular witness, one must choose at least one of

    A_r: delete (r,j)
    B_r: delete (i,r+1)
    C_r: add (r,r+1).

The d triples of cells are pairwise disjoint. At the lower bound, exactly one choice is used per r and there are no other edits. For any j≤r<s<i, the witness on rows r,i and columns j,s+1 still survives unless the choice at r is A or the choice at s is B: its upper-right chord (r,s+1) is not available among the d triples. Thus the word of choices is a run of A's followed by a run of B's, with at most one C between them. In particular a B before an A, or two C's, are impossible.

These words suffice. Before the transition the edited rows omit only j, and after it the nonmarked rows are full prefixes. The distinguished row i is itself a prefix with j missing; it contains all the earlier edited rows, and is contained in every later full row from the transition onward. If there is a C at r, that row is the full prefix through r+1; it contains the distinguished row and matches the next full prefix whenever that next row is not itself i. Unedited rows outside the interval remain comparable to all of these. This proves nestedness, including the empty-run and d=0 cases. There are d+1 transition positions without C and d choices with C.

For d=1 and no chords this recovers the two endpoint repairs of the two-hole classification. Exhaustive edit enumeration through n=6 tested 547,022 boards (prescribed marks counted separately), finding 196 minimum repairs over 56 targets and none below the predicted cost.

This is a robustness result for the abstract comparison bank. It addresses minimum geometric changes to make all positive-mask fibers independent, not whether the comparisons occur in a single consecutive-prime triangle or whether Rule 30's stationary center is eventually periodic.

# Exact multiplicity costs one more state at the 2,359-port Gilbreath peak

[Riemann's leaf peel](https://github.com/eliottcassidy2000/math/blob/4bc9675b5c32ab495f7751b7cc648e104a6cfba8/research/riemann-gilbreath-peak-exact-fresh-width-2289-leaf-reduction.md) gives fresh Boolean width 2,289 at the large 2,909-wheel cut. An independently rerun reconstruction gives the same 2,282 forced stars, the same five cores, and the matching fooling set of size 2,289. If every accepted word must use **exactly one** new cut port, the optimum rises to **2,290**. More generally, if every accepted word must use exactly q distinct ports, the optimum is
```
2289 q + ceil(q/2).
```
These are counts of distinct compatible **cut ports**, not counts of internal paths on either shore. New states with identical incoming and outgoing languages are allowed and count as distinct ports. If all that is needed is *at least* q ports, e.g. survival of q−1 erased ports, **2,289 q** suffice and are necessary.

## Exact-multiplicity leaf reduction

At a left leaf with unique neighbor v, exactly q rectangles must cover the leaf cell. All q have right shore {v}. Remove those rectangles and remove column v from every other rectangle; the remaining graph still has exact multiplicity q. Conversely q copies of the full star at v plus a precise cover of the residual graph give exact multiplicity q on the full graph. The step costs exactly q, and is symmetric for a right leaf. It preserves the exact multiplicity even though enlarging the forced stars *without first trimming the other rectangles* need not do so.

There are five remaining components. Four have Boolean-cover size 1,2,1,1, respectively, and a partition of the same size. In the only nontrivial such case the support is
```
1111
1111
0101
```
Partition into columns 2,4 with all rows and columns 1,3 with just the first two rows (one-based). So these four components cost exactly 5q: repeat their disjoint partitions, and a fooling set of size five across components gives the lower bound.

## The seven-cell core

The exceptional core is
```
111
101
110
```
Its Boolean-cover size is 2, but its ordinary matrix rank is 3. For q=1 it needs three disjoint rectangles. For arbitrary q, distinguish the two cells (row 2,column 3) and (row 3,column 2), with one-based indexing. No legal rectangle contains both. Exactly 2q rectangles are anchored at them. Call four other cells the arms: (row 1,column 2), (row 1,column 3), (row 2,column 1), (row 3,column 1).

Each anchored rectangle can cover at most one arm unless it also covers the center of the two 2-by-2 squares, namely (row 1,column 1). At most q anchored rectangles can cover that center, by exact multiplicity, so the anchored rectangles supply at most 3q arm incidences. An unanchored rectangle can cover at most two arms: three would require one of the anchor cells or a zero cross-cell. Thus supplying the required 4q arm incidences costs at least ceil(q/2) rectangles in addition to the 2q anchors.

For q=2, use one copy of each full 2-by-2 square containing an anchor, then the last two cells of row 2, the corresponding arm pair in row 3, and the last two cells of row 1. Explicitly those single-row sets use columns {1,3}, {1,2}, {2,3}, respectively. Each positive cell is covered twice. For q=1, partition as rows {1,3} × columns {1,2}, row 2 × columns {1,3}, and the remaining cell (1,3). Combining these designs gives the optimum 2q+ceil(q/2) for all q. An exhaustive small DP independently verified q=1 through 5, with core costs 3,5,8,10,13.

Adding the stars and cores yields the advertised formula. For redundancy without exact multiplicity, the full fooling set requires q rectangles for each of its 2,289 cells, and each rectangle can serve only one fooling-set cell. Repeating any minimum ordinary cover q times attains the lower bound. For example the whole cut needs 4,578 ports to survive one erasure, but 4,579 if all words must have *exactly* two distinct ports. With one port per word the ordinary support rank is also 2,290: every leaf pivot adds one, and the five core ranks are 3,1,2,1,1. This is the small cost of asking for a binary incidence factorization instead of a Boolean one at this cut, not a change to the finite sieve cutoff or the prime-gap conjecture.

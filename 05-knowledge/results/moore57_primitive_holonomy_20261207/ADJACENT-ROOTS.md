# Adjacent-root conservation of the rectangle defect

A symmetry-free follow-up to the [primitive holonomy reduction](README.md). Both roots in this note are actual vertices; this is not only a change of fiber labels.

Let \(x,y\) be adjacent in a hypothetical diameter-two Moore graph of degree \(d\), \(n=d-1\), including the known cases \(d=3,7\). Write \(r_i\) for the other neighbors of \(x\) and \(c_j\) for the other neighbors of \(y\). Each \(r_i,c_j\) pair has distance two: adjacency would make a quadrangle through \(xy\). Their unique common neighbor is a cell \(v_{ij}\), and all cells are distinct. Otherwise one common neighbor would be adjacent to two \(r_i\)'s or to two \(c_j\)'s, making a quadrangle. The \(n^2\) cells exhaust the vertices outside the two endpoint neighborhoods.

Let \(B\) be the cell adjacency matrix on \((i,j)\). Every edge joins distinct rows and distinct columns. Between each pair of distinct rows there is exactly one matching, with permutation \(P_{ii'}\) on the columns (each cell has \(n-1\) grid neighbors, at most one per other row by girth). Similarly \(Q_{jj'}\) matches columns. Equivalently, \(P_{ii'}\) is the branch-triangle return in the \(x\)-rooted leaf chart with the branch \(y\) used as base; \(Q_{jj'}\) is the corresponding return in the \(y\)-rooted chart.

Reflect a grid edge across its two off-diagonal corners, \(\{v_{ij},v_{i'j'}\}\mapsto\{v_{ij'},v_{i'j}\}\). This reflection is either partial transpose of \(B\), since \(B\) is symmetric. Thus the number of grid edges whose reflection is missing is
\[
\Delta(xy)=\frac12\sum_{i\ne i'}(n-\operatorname{fix}(P_{ii'}^2))
          =\frac12\sum_{j\ne j'}(n-\operatorname{fix}(Q_{jj'}^2)).
\]
For each row block the reflection sends the matching to its inverse. Its two entries agree at exactly the fixed points of the square, proving both counts. In particular **the total number of marks in two-cycles, weighted over the entire beam of rooted triangle returns, is conserved across re-rooting at the other end of an edge**. Total involutivity at a seam is therefore shared by both ends even though their groups need not be the same. Equality does not identify the cycle types or imply any graph automorphism.

There is a direct cycle interpretation. Every grid edge gives two simple six-cycles containing \(xy\), via the paths
\[
x,r_i,v_{ij},v_{i'j'},c_{j'},y
\quad\text{and}\quad
x,r_{i'},v_{i'j'},v_{ij},c_j,y .
\]
Conversely every six-cycle through \(xy\) uses one grid edge in exactly this way. Its middle vertices must be outside the two endpoint neighborhoods, since a nearer placement would make a triangle or quadrangle. Hence there are exactly \(n^2(n-1)\) six-cycles through any edge of the full Moore graph. Rectangle reflection pairs or fails to pair these seam paths depending on the reflected edge, so \(2\Delta(xy)\) of those six-cycles have a missing rectangular partner. This is not the same as the aggregate hexagon count in the single-root leaf graph.

## Gewirtz lower bound and the Hoffman–Singleton control

At degree 57, if \(x\) has either of the two surviving Gewirtz holonomies, then in the \(x\)-chart each branch edge \(y,i\) meets at least six non-involutory triangle returns, by the \(d_{yi}\le49\) bank-swap bound in the main note. Summing over 56 choices of \(i\), every triangle through the base branch \(y\) is counted twice. Thus at least 168 unordered \(P\)-blocks are non-involutory. The checker enumerates the derangement classes: every non-involutory derangement in either action moves at least 48 slots when squared (at most four slots can lie in two-cycles). Consequently
\[
\Delta(xy)\ \ge\ 168\cdot48=8064.
\]
So **at least 16,128 of the 172,480 six-cycles through that edge** have a missing rectangular partner, and the same defect is visible from the other root even if it has alternating or symmetric holonomy. For Hoffman–Singleton the exact rooted replay gives \(\Delta(xy)=0\) at every edge. This is a quantitative failure of the “copy the six-slot involutions” strategy in the small 56-slot actions, not an upper bound that contradicts existence.

One possible next step is to count how the missing rectangular partners can share their two marks across adjacent seams at a vertex. Counting unmarked six-cycles alone discards which side of the rectangle is absent.

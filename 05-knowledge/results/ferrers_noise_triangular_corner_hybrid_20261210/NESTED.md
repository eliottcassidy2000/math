# Exact all-budget optimizer among nested anchored corners

The additive antidiagonal rule from the large-bank calculation in [the triangular-corner note](README.md) survives **all finite pivot and star corrections**. For any n and Q and any prescribed number K of erased cells, when restricted to anchored nested corners (Ferrers downsets in the top-right depth coordinates), the exact optimal erased shapes fill the earliest antidiagonals and then take any subset of the final tied antidiagonal. No asymptotic assumptions are required. The result does not include nonnested designs.

Suppose (r,c) in row depth and reverse-column depth is a legal next corner-addable cell. Thus the r−1 earlier rows already have length at least c, row r has exactly c−1 cells, and later rows have at most c−1. Its ordinary column index is j=n+1−c. To newly kill a rectangle at a pivot i<j, it is necessary and sufficient that row r and column j be retained, that the earlier r−1 rows not be retained, and that the later c−1 columns not be retained. The pivot must be in r≤i<j; there are j−r such pivots. There is no contribution for i=j, since its nonempty random tail would lie entirely in those c−1 forbidden columns. Larger pivots cannot see j. Consequently the newly killed rectangular mass is (j−r)π² Q^{-(r+c−2)}.

The only affected star correction is on row r, whose number of available entries drops from m=n−r−c+1 to m−1. The change in the correction subtracted is (Q−1)Q^-n(Q^m−2). Therefore the exact scaled loss gain is
\[
\boxed{
w_{r,c}=Q^{-(r+c-2)}\bigl[\pi^2(n+1-r-c)-\pi\bigr]+2(Q-1)Q^{-n},
\quad\pi=1-Q^{-1}.
}
\]
Every shape can be built by corner additions, so its precise variance loss is the sum of these weights. They are strictly decreasing in r+c: put d=n+1−r−c≥1 and compare d+1 against d; the nonconstant part of the difference is a positive factor times (Q−1)π²d, using (Q−1)π=Qπ². Hence initial antidiagonals maximize the sum at every budget. Ties on the last antidiagonal are harmless, since every predecessor lies on an earlier one.

The exact formula was compared to direct Walsh sums on every anchored nested shape over F₂ through n=6: 2,5,14,42,132 cases at sizes 2 through 6. The same correction that destroys single-row stars on the entire tile leaves a simple additive price in this restricted design class.

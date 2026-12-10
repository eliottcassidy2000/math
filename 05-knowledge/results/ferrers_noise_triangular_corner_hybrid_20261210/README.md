# A triangular corner buys a sharper fixed-entry decorrelation rate

Use the marked finite-field Ferrers correction and the [exact spectral rectangle with star corrections](https://github.com/eliottcassidy2000/math/commit/6b0f8664391ce6d141882567a02dc1204e68bfa9). Here Q is the field size, π=1−1/Q, and the retained correlation is the proportion of spectral mass avoiding the refreshed entries. The normalization V_n=n+O_Q(1) is from the rectangle theorem. The observations below concern diagonal-fixed independently resampled entries, not native tournament dynamics.

Measure row depth a from the top and column depth b from the right (original column n+1−b). Refresh the **triangular corner**
\[
E_h=\{(a,n+1-b): a,b\ge1,\ a+b\le h+1\},\qquad K_h=h(h+1)/2,
\]
assuming 2h≤n. Then for h=o(n),
\[
\operatorname{Corr}(E_h)=(1+\pi h)Q^{-h}(1+O_Q((h+1)/n)).
\]
At equal budget, its exponential factor is Q^(-sqrt(2K)+O(1)), instead of the square corner's Q^(-sqrt(K)+O(1)). No optimality is asserted among all erasure designs.

A stronger construction combines this corner with a matching on the next k rows and the next k columns (not sharing their endpoints with the triangle). Put v=1−π². For 2(h+k)≤n,
\[
\operatorname{Corr}\ll_Q (h+1)Q^{-h}\left(v^k+\frac{h+k+1}{n}\right).
\]
In particular if K/(log n)^2→c>0, spend k=ceil(log n/|log v|) on the matching and the rest on the largest triangular corner. Then this fixed-entry design yields
\[
\operatorname{Corr}\le n^{-1-\sqrt{2c}\log Q+o(1)}.
\]
The matching spends only a lower-order part of the budget but removes the full n-sized bulk contribution. The triangle uses the remaining budget to suppress the boundary.

## Exact triangle calculation

Discard draws with no kept row or with empty random tail after pivot i, as required by the nonempty-support rectangle reading. Put x=Q^{-h}. If i≤n−h and the first kept row is r≤min(i,h), its probability is π Q^{-(r−1)}. Its neighborhood alone is the union of neighborhoods of all kept rows, because the erasure shape is nested. Thus the last h+1−r columns must all be omitted, and there must be at least one further kept tail column. This first-row case contributes exactly
\[
\pi x(1-Q^{-(n-i-h-1+r)}).
\]
If i>h there is also a contribution x(1−Q^{-(i−h)})(1−Q^{-(n−i)}) from keeping none of the first h rows but at least one later row. If i>n−h instead use the first kept *tail column* by depth j from the right, with 1≤j≤n−i. Its neighborhood dominates those of every other kept column, including the forced pivot column. Its contribution is π x(1−Q^{-(i-h-1+j)}). It needs a kept row outside the forced omissions.

Sum these terms over i to get the surviving nonempty rectangular mass. For an exact covariance subtract the star corrections, which for a row with m unrefreshed upper entries sum to
\[
Q^{-n}\left[Q(Q^m-1)-2m(Q-1)\right],\qquad
m=n-r-\max(0,h+1-r)\quad\text{on row }r.
\]
This comes directly from summing the coefficient for each nonempty allowed star. The complete formula is implemented in the replay.

For the asymptotic, the central n−2h pivots have (1+π h)x as their nominal upper mass. The summed empty-tail and empty-row corrections there are O_Q(x) by geometric sums. The omitted boundary pivots contribute at most O_Q((h+1)^2 x), since even there there are at most h first-row/column cases each contributing π x. Star corrections sum to O_Q((h+1)x), since m≤n−h−1 on the first h rows and the later terms decay geometrically in r. Dividing by V_n gives the claim, uniformly at the exponential scale.

For the hybrid, at central pivots all selected matching endpoints are available on the strictly crossing rows and columns. They are independent of the triangular-corner choices and their avoidance contributes v^k. The other O(h+k+1) pivots have the same individual upper bound as with the triangle alone. The nonnegative spectrum is bounded by the rectangle measure, so removing the star corrections only helps the upper bound.

## Why the triangle is the right bulk calculation for nested corners

For a general origin-anchored Ferrers erasure with row lengths d_r nonincreasing (and eventually zero), central-pivot avoidance before the finite-boundary subtractions is exactly
\[
\sum_{r\ge1}\pi Q^{-(r-1+d_r)}.
\]
This may be viewed as the infinite two-bank central model, or with the usual no-kept-row term past a finite bank. Adding the sth cell of row r reduces this probability by π² Q^{-(r+s−2)}. Therefore among *nested anchored* corners at a fixed budget the exact bulk optimum is to fill antidiagonals in increasing order of r+s; ties on the next antidiagonal are arbitrary. Such an initial choice is a Ferrers shape because all predecessors of a cell lie on earlier antidiagonals. This optimality statement does not include matchings or nonnested corner designs.

The companion replay compares the finite triangular formula against direct Walsh masses for all h with 2h≤n≤6 over F₂, and prints the large-n normalization check through h=30.

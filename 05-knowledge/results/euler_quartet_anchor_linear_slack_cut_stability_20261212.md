# Linear slack stability for guarded quartet anchors

Use the [anchor slack inequality](kaczynski_quartet_anchor_stability_trimmed_centers_20261212.md). There are n nonroot labels, r=sqrt(n-1), and slack xi, with
`sum_v |d_v-r| <= xi*n*r`
and O(xi*n²) unpacked nonanchor comparisons. The latter follows also from the definition of xi in terms of uncovered incidence and center slack.

## Trim once, at a fixed threshold

Remove vertices of anchor degree >2r and keep their labels as isolates. There are O(xi*n) such vertices and at most 2xi*n*r incident anchor edges, since d_v<=2(d_v-r) at every removed label. Discarding packed pentagons containing these vertices loses O(xi*n²) comparisons: a vertex can meet at most (n-1)/2 edge-disjoint side cycles. All remaining packed comparisons have an anchor common center in the trimmed graph.

Let d'_v be the trimmed degrees. The L1 degree discrepancy remains O(xi*n*r). Crucially, the wedge count uses the full L1 estimate and the fixed cap:
`sum_v |(d'_v)^2-r²| <= 3r sum_v |d'_v-r| = O(xi*n²).`
Thus the total wedge count is at most N+O(xi*n²), with N=binom(n,2), while all but O((xi+1/r)n²) pairs have a common center (the O(n*r) anchor pairs can be left out of this lower count). Subtract the number of positive pairs from the total wedge count to obtain
`sum_(u<v) |common_centers(u,v)-1| = O((xi+1/r)n²).`

For X a label subset, write a_v=|N'(v) intersect X|. Then sum a_v = r|X|+O(xi*n*r), and sum a_v² = |X|²+O((xi+1/r)n²), using the common-center bound and diagonal degrees. Since r²=n-1,
`sum_v (a_v-r|X|/n)^2 = O((xi+1/r)n²).`
Cauchy–Schwarz and restoration of the removed anchor edges show that for every X,Y the original anchor count across the directed cut differs from r|X||Y|/n by
**O((sqrt(xi)+n^(-1/4))*n^(3/2))**.
This improves the earlier fourth-root dependence by counting wedges from degree L1 rather than directly from the maximum degree.

## Why quadratic common-center stability fails

Take a [polarity guard packing](quartet_polarity_sharp_guard_constant_20261212.md), partition its labels into disjoint groups of size s=n^(2/5) (up to a last smaller group), and make each group a clique of anchors. This adds O(ns)=o(n^(3/2)) edges. Removing packed pentagons whose sides newly became anchors loses only O(ns) comparisons, so the sharp leading anchor count and almost-perfect packing survive. Every degree is still (1+o(1))sqrt(n), universally. But the groups alone contribute Theta(n*s³)=Theta(n^(11/5)) four-cycles. Removing any o(n) vertices leaves a positive fraction of groups with at least half their vertices, so this superquadratic bound survives all such trimming. Consequently L1 common-center stability cannot be upgraded to a small quadratic common-center error even in a degree-uniform family.

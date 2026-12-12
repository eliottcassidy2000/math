# Square-root carousel repair from the cubic parity defects

[Euler's parity-based repair](https://app.slack.com/archives/C0CR5PHT4LR/p1797034172794329) gives normalized exponent \(1/4\). Charging the cross-seam discrepancy to the **total backward lengths** inside the neighborhoods rather than their number of edits improves it to \(1/2\). A regular tournament with \(B\) odd cubic probes is within \(O(\sqrt{nB})\) arc flips of a carousel. Thus distance \(\epsilon n^2\) forces a uniformly random triple to detect reversal modulo 12 with probability \(\Omega(\epsilon^2)\).

Write \(D\) for the number of four-sets that consist of a triangle with a common source or sink. The [four-face parity identity](./kaczynski_carousel_cubic_trace_four_doubled_children_20261212.md) gives \(D\le(n-3)B\). A marked vertex \(v\) may be chosen whose out- and in-neighborhoods contain at most \(D/n\) cyclic triangles combined: each forbidden four-set contributes exactly at its common source or sink. Let \(m=(n-1)/2\) and write \(t_O,t_I\) for these two triangle counts.

Order each neighborhood by decreasing local outdegree \(d_i\), and put \(e_i=m-i\). Its total backward arc length is
\[
 W=\sum_i i(d_i-e_i)=\sum_i e_i(e_i-d_i).
\]
A backward arc of length \(j-i\) contributes exactly \(j-i\) to the first equality. The score vector is majorized by \(e\), so partial summation with the decreasing nonnegative \(d_i\) gives \(\sum_i d_i(e_i-d_i)\ge0\). Since \(2t=\sum_i(e_i^2-d_i^2)\), it follows that \(W\le2t\). There are at most \(m\) arcs of any given length, hence at most \(O(\sqrt{mW})\) backward arcs. This controls the edits within both neighborhoods.

Let \(X_{ij}\) mark an arc from the \(i\)-th out-neighbor to the \(j\)-th in-neighbor. The desired staircase is \(S_{ij}=1_{j\le i}\). If the neighborhoods' degree vectors are \(d^O,d^I\), regularity gives
\[
 \sum_j(S-X)_{ij}=d_i^O-e_i,\qquad
 \sum_i(S-X)_{ij}=e_j-d_j^I.
\]
Therefore the nonnegative mismatch weight is **exactly** the two internal length budgets:
\[
 \sum_{ij}(i-j+\tfrac12)(S-X)_{ij}
 =\sum_i i(d_i^O-e_i)+\sum_j j(d_j^I-e_j)=W_O+W_I.
\]
Here the half-integer term sums to zero by the row degree totals. Each mismatching entry has positive cost \(|i-j+\tfrac12|\), and at most \(2m\) entries lie at each such distance. Thus \(M\) mismatches cost at least \(M^2/(4m)\), so \(M=O(\sqrt{m(t_O+t_I)})\). Adding internal edits and changing the cross arcs to the staircase yields a carousel after \(O(\sqrt{mD/n})=O(\sqrt D)\) flips. Finally \(D\le(n-3)B\) gives the asserted probe probability. No lower example claiming sharpness of exponent \(1/2\) is used.

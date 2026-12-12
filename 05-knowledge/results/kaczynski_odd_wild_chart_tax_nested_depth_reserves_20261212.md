# Reserving the deep layers strengthens the odd-prime chart tax

Continue [Hadamard's odd-prime incidence criterion](hadamard_odd_wild_chart_tax_by_residue_fiber_incidence_20261212.md). In the wild Grassmann query game with r relations, s output coordinates, and precision E, the exact unknown-chart bound is
\[
 Er(p^s-1)+(p^s-1)/(p-1)
\]
whenever \(r,E\ge2\) and
\[
 \boxed{ r\bigl(2-1/p-p^{-(E-1)}\bigr)
 < (p^r-1)/(p^{r-1}-1). }
\]
In particular this covers **all depths for r=2 at every odd prime**, and all depths for \(2\le r\le(p-1)/2\) for arbitrary odd p. This adds high-depth cases where the unweighted incidence criterion does not apply (e.g. p=3,r=2,E=5,s=2 yields 84 instead of 80 with a supplied chart).

## The outer and inner test budgets cannot be spent twice

Work in one projective residue-output slice along the least-depth transcript, and take a scalar chart centered at the surviving \(w=0\) as in Hadamard. Its nonempty rejection cylinders take the form
\[
 u\cdot w=b\bmod p^t,\qquad v_p(b)=t-1.
\]
The \(u\) are primitive for deep rejections \(t\ge2\). All nonzero \(w\) must be covered. Each slice costs at least \(m_0=Er(p-1)\) assigned queries by the known-chart cyclotomic bound. Suppose equality is possible and that every nonempty cylinder is deep.

For each \(1\le k\le E-1\), restrict the cover to \(w\in p^k(\mathbb Z/p^E)^r\). Tests with \(t\le k\) become impossible, and division by \(p^k\) turns the rest into zero-excluding tests at precision \(E-k\). This restriction also covers every nonzero point of its own chart, so the same scalar lower bound forces
\[
 \#\{t\ge k+1\}\ \ge\ (E-k)r(p-1).
\]
Thus to maximize the outer-fiber coverage \(\sum p^{1-t}\) with at most \(m_0\) tests, put exactly \(r(p-1)\) tests at each depth \(3,\ldots,E\), with all \(2r(p-1)\) remaining tests at depth 2. To justify this optimization, the given tail-count lower bounds say the actual depth multiset is stochastically no shallower than this one, and \(p^{1-t}\) decreases with depth. Empty cylinders cannot improve the maximum. The total outer capacity is at most
\[
 2r(p-1)/p+r(p-1)\sum_{t=3}^{E}p^{1-t}
 =r(2-1/p-p^{-(E-1)}).
\]

On each nonzero residue fiber a depth-t cylinder with primitive u contributes a fraction \(p^{1-t}\) only if that fiber is orthogonal to its first digit. Each such u is orthogonal to exactly \(p^{r-1}-1\) nonzero residue fibers. Summing their coverage forces \(\sum p^{1-t}\ge(p^r-1)/(p^{r-1}-1)\), as in Hadamard. The boxed inequality contradicts that capacity. Therefore with an extremal known-chart number of tests, there must be a shallow one. Rotate the chart to discard that query: as in Hadamard and Euler, it excludes no graphs in the chart transverse to its residue. The remaining tests would have to meet the same \(m_0\) lower bound. Thus the slice needs \(m_0+1\) and the known pivot construction is sharp.

For r=2 the right side is p+1, while the left side is less than 4 for every odd p. For \(r\le(p-1)/2\) the left side is less than p−1, while the right side is strictly greater than p. Both follow uniformly in E. At E=2 the boxed inequality reduces to Hadamard's original one. It does not settle the ranges beyond the displayed criterion.

This is a finite chart-query result. The reason depth no longer appears in the worst side of the inequality is that the deepest tests are already committed to surviving deep fibers; counting them again as full second-layer tests gives the weaker bound.

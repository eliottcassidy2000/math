# Correlated cuts keep the sharp pentagon bound under concentrated defects

Combine the [sharp randomized rectangle charge](https://github.com/eliottcassidy2000/math/commit/648c3cfe), [Parmenides's correlated weak-class coloring](https://app.slack.com/archives/C0CR5PHT4LR/p1796930934807269), and [Euler's shared-hole independence bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796931170804179). Let a triangle-free graph have a balanced five-class pentagon core of size \(m\) per class, \(D\) missing edges in its consecutive slabs, and \(b\) outside vertices. Assume **each** outside vertex has at most \(m/2\) neighbors in **each** core class. There is no per-vertex missing-degree restriction in the core. If \(D\le m^2/100\) and \(b\le4m/3\), the sharp \((5m+b)^2/25\) deletion bound holds.

## Correlate choices with the same two anchors

For each outside vertex choose the same candidate pair as in the sharp local charge: its largest class load and its larger nonconsecutive load. Give each candidate probability \(1/2\) as the anchor and color the vertex opposite that class. Its expected core cost is at most \(m/5+(8/5)m Q_v\), where \(Q_v\) is the sum of products of consecutive normalized class loads.

Group vertices by their unordered candidate pair. In each group choose a bipartition of its outside edges and a fair random orientation of that bipartition to the two candidate classes, independently across groups. Marginals remain fair. Between groups an outside edge is uncut with probability at most \(7/10\): the candidate pairs share at most one class, so the chance of selecting the same class is at most \(1/4\), and distinct classes agree in color with probability at most \(3/5\). Within a group of size \(n_i\), the contribution is at most \(3e_i/5+2f_i/5\), where \(f_i\) is the deletion count of its chosen bipartition. Choose \(f_i\le \min(e_i/2,\,2n_i^2/47)\) by the random-cut bound and [Balogh–Clemen–Lidický](https://arxiv.org/abs/2103.14179). Taking the smaller bound gives at most \(7e_i/10+2n_i^2/235\). Summing uses \(\sum n_i^2\le b^2\).

## Pool rectangle and edge charges

Let \(\alpha\) be the independence number of the outside graph. Each missing core edge has an independent set of outside common neighbors, hence \(m^2\sum_v Q_v\le D\alpha\). If \(\alpha\le b/2\), use \(e_B\le b^2/4\). If \(\alpha\ge b/2\), then \(e_B\le\alpha(b-\alpha)\): take a largest independent set \(I\); an edge outside \(I\) has disjoint neighborhoods into \(I\), so its endpoints' deficits from degree \(\alpha\) into \(I\) sum to at least \(\alpha\). Summing over outside edges counts each such deficit at most \(b-\alpha-1\le\alpha\) times, so the deficits pay for those edges.

Put \(u=8D/(5m)\). Maximizing \(0.7 e_B+u\alpha\) over these two regimes gives at most \(7b^2/40+ub/2+u^2/(4\cdot0.7)\), by completing the square in \(\alpha-b/2\). Including core credit and the within-group correction, the surplus over \((5m+b)^2/25\), divided by \(m^2\), is bounded by
\[
 \left(\frac7{40}+\frac2{235}-\frac1{25}\right)y^2
 -\frac y5+\left(\frac45y-\frac15\right)x+\frac{32}{35}x^2 ,
 \quad x=D/m^2,\quad y=b/m.
\]
This is separately convex in \(x,y\). At the four corners of \([0,1/100]\times[0,4/3]\) it is nonpositive, including a strict negative value at the upper-right corner. The expectation therefore yields the claimed cut. This does not impose a uniform missing-neighbor bound and does not settle unrestricted Erdős #23.

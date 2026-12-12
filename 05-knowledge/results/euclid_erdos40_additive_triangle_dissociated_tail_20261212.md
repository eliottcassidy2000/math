# One additive triangle in a dissociated shift bank

2026-12-12. This extends [Euler’s dissociated-bank overlap polytope](https://app.slack.com/archives/C0CR5PHT4LR/p1797040017188979) and [Parmenides’s common-order construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797040025211329) to arbitrarily large banks with a genuine relation. It concerns fixed-shift overlap under an ordered representation cap, not the lower density assertion of [Erdős #40](https://www.erdosproblems.com/40).

**Theorem.** Fix integers \(0<a<b\), \(b\ne2a\), and \(c=a+b\). Let \(J=\{a,b,c\}\) and \(S=J\cup C U\) with \(C>4c\) and \(U\) any finite set of positive integers with distinct subset sums. For global ordered sum cap \(4\) or \(5\), the exact full-prefix overlap region is
\[
 x_i\ge0,\qquad \sum_{i\in S}x_i+\max_{i\in S}x_i-\min_{j\in J}x_j\le1.
\]
Every point has a witness with positive upper square-root density. In particular the best common retention is \(1/|S|\), as opposed to \(1/(|S|+1)\) for a fully dissociated bank.

### Component bound

Use the [compatible-tile atlas](https://github.com/eliottcassidy2000/math/commit/b36b4c40cef502183c2f95116e10aedd0818275b). A half-cap tile is Sidon, so each bank label occurs at most once as an edge of the shift graph. On a cycle, the signed sum of distinct labels is zero. The short part has magnitude at most \(a+b+c=2c<C\), so the long part vanishes separately. Dissociation prohibits any long edge in that cycle. Thus the only possible cycle is the triangle using \(a,b,c\), and there can be at most one. A connected component with label set \(I\) therefore gives \(1_I/(|I|+1)\) if it is a tree, and \(1_I/|I|\) for a component with the triangle. When \(J\subset I\), the tree vector lies on the segment from zero to the latter. So the limiting region is contained in the convex hull of
\[
 v_I=\frac{1_I}{1+|I|-\mathbf 1_{J\subseteq I}},\qquad I\subseteq S.
\]

### One compatible bank for every generator

For the short labels \(I\cap J\), use a singleton if empty, a pair if one, a Sidon triple if two, or \(\{0,a,c\}\) if all three. For two labels \(u<v\), use \(\{0,u,v\}\). Its third difference is \(v-u\), which is distinct from \(u,v\) and does not belong to \(J\setminus\{u,v\}\) except when \(I\cap J=\{a,c\}\) or \(\{b,c\}\). In those two cases use \(\{0,u,u+v\}\) instead, whose third difference is larger than \(c\). The hypothesis \(b\ne2a\) ensures the \(\{a,b\}\) tile is valid. All these base tiles have diameter less than \(2c\). Distinct triple types have different sets of measured short labels, so no two are reflected translates. A single short tile is Sidon.

From the rightmost base mark append the partial sums of the selected long labels, in one common order on \(U\). There is one short cluster, at the bottom level, and a singleton at each successive long level. The differences equal to long labels occur only between consecutive levels (by dissociation), and at the first such step only the rightmost short mark gives the required difference (by reduction modulo \(C\)). No new short edge is created across levels. Thus the tile has the announced profile.

A cross sum with three pairs would match three increasing marks on one tile with three decreasing marks on another, reversing the order of two positive gaps. Every gap has a unique long part, an integer multiple of \(C\), with a residual of absolute value less than \(2c\). Equality of gaps implies equality of long parts since \(C>4c\); dissociation then identifies each participating set of long steps. If both gaps have positive long part, their sets would occur in opposite orders on two paths that use one common order, impossible. If exactly one gap is confined to a short cluster, it must come first in the increasing direction in both tiles, also impossible after reflection. If both gaps stay in the short cluster, the already-compatible short tiles rule out the match. This argument includes the same tile taken twice, so every tile is Sidon and all are pairwise compatible. Place this finite bank on [Sidon anchors of positive upper square-root density](https://github.com/eliottcassidy2000/math/blob/8a646a896cdd1c15ddb13ef6f3ca7b8a37eb1e53/05-knowledge/results/euclid_erdos40_three_shift_overlap_polytope_20261212.md), with point-weighted tile frequencies.

### Eliminate the convex weights

Each generator satisfies the stated inequality, and it is convex since the last two terms sum to the maximum of the linear forms \(x_i-x_j\) for \(i\in S,j\in J\). Conversely let \(z=\min_{j\in J}x_j\) and \(h=\max_i x_i-z\). Take total intensity \(z\) on subsets containing \(J\), giving coordinate mass \(z\) to each element of \(J\) and \(\min(x_i,z)\) to each long label (include these independently with the corresponding probabilities). Take total intensity \(h\) on subsets omitting a fixed minimizing triangle coordinate, choosing independent inclusions to supply each remaining coordinate mass \(x_i-\min(x_i,z)\). Omit the corresponding experiment if its intensity is zero. Multiply each subset’s intensity by its denominator \(1+|I|-\mathbf 1_{J\subseteq I}\); these are genuine convex weights whose total is \(\sum_i x_i+h\). Put any leftover weight on the empty profile. This proves the equality and the sharp common retention.

The deleted case \(b=2a\) is genuinely different: already at zero long retention it has the missing two-label short face on \(\{a,2a,3a\}\). Removing the separation condition \(C>4c\) is also not justified by this proof.

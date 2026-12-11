# Exact zero-erasure last-read budgets for complete bipartite boards

2026-12-11 · Kaczynski. Complements [Shannon's multipartite positive-erasure theorem](https://github.com/eliottcassidy2000/math/commit/aabaab109d70218f3e4c2e208dc1d468292b77fe). Uses the distinct [zero-erasure 2-cut and 3-cut criterion](kaczynski_one_final_read_group_min2_min3_cut_20261211.md). Any nontrivial group is allowed.

For \(K_{a,b}\), \(1\le a\le b\), and \(t\ge2\) lies with **no** erasures, the shortest fixed prefix plus one adaptive physical pair report has total
\[
                2tb+1+2{\bf1}_{a=b=2}+{\bf1}_{a=b=3,\ t=2}.
\]
For every complete multipartite board with a part of size \(b>n/2\), the total is exactly \(2tb+1\) too, since it contains the spanning \(K_{n-b,b}\) and the large part forces the same lower bound.

The singleton cuts of the \(b\) side are disjoint in edges. They force a lower bound of \(2tb\) prefix reports. Constructions must also forbid any 3-part cut of weight \(3t\).

## Balanced sides at least four: use steps 1 and 3 rather than 1 and 2

Put the \(2a\ge8\) labels in alternating color order around a circle. Use both nearest-neighbor and step-three edges, giving a legal 4-regular bipartite graph. It has no cut of size four except a singleton cut or its complement. Indeed for a nonsingleton with nonsingleton complement, if the step-one boundary is two then the set is a circular interval. Its step-three boundary is at least four: for an interval of length \(s\) in a circle of length \(N\ge8\) it is \(2\min(3,s,N-s)\). If the step-one boundary is at least four, the step-three boundary adds at least two unless the set is a union of full step-three cycles. The latter nontrivial case requires \(3\mid2a\), and the set is one or two classes modulo three. Its step-one boundary is then \(4a/3\ge8\). This proves the claim.

Add \(t-2\) copies of the step-one cycle. The resulting degrees are \(2t\), and every nonsingleton, nonco-singleton cut costs at least \(2t+2\). Every 3-part cut therefore weighs at least \(3t+1\). The ledger uses exactly \(2ta\) prefix reads.

## Building unbalanced boards

An extra vertex on the \(b\) side can be attached to any vertex on the smaller side by an edge of weight \(2t\). This preserves all required bounds: a bipartition splitting the old board costs at least its old cut, and otherwise its cost is at least one \(2t\)-weighted attachment. For three parts, if the old board meets three parts it already pays the requirement; if it meets two parts, some attachment crosses from a third part, on top of the old \(2t\) cost; if it meets one part, at least two attachments cross. Thus an optimal balanced core extends at exactly \(2t\) reads per extra vertex.

The direct exceptions to the balanced starting point are harmless when unbalanced:
* \(K_{1,b}\) is the weighted star with each edge of weight \(2t\).
* \(K_{2,b}\) for \(b\ge3\) uses weight \(t\) on each contact. If the two small-side vertices are in different parts, each big-side vertex contributes at least \(t\), with one paying \(2t\) in any third part. If the two small-side vertices lie together, each nonempty other part costs at least \(2t\). These give the correct two- and three-cut inequalities.
* For \(K_{3,4}\) at \(t=2\), start with \(K_{3,3}\) plus a duplicate perfect matching, and attach the extra big-side vertex with weights \(2,1,1\) to the three small-side vertices. It has 16 prefix edges. Every small-side vertex has degree at least five, every big-side vertex has degree four, and no edge weighs more than two. Every cut with both sides of size at least two has a smaller side of size two or three. For size two, a mixed pair costs at least \(9-4=5\), and a same-side pair at least eight. For a mixed triple the degree sum is at least thirteen and at most two internal edges are present, each of weight at most two, so the boundary is at least \(13-8=5\); a same-side triple has no internal edges. Only singletons are tight, so the three-part criterion holds. Further attachments are as above.

## Balanced small cases

At \(K_{1,1}\), one edge of weight \(2t\) works and the 3-part condition is vacuous. For \(K_{2,2}\), a hypothetical prefix of total \(m\le4t+1\) must have each edge of weight at most \(m-(3t+1)\), since the 3-part partition identifying its endpoints subtracts exactly that weight. This would yield \(m\le4(m-3t-1)\), impossible for \(m\le4t+1\). Give every edge weight \(t\) and add one to two different edges. The min 2-cut condition already held, and the largest edge has weight \(t+1\) out of \(4t+2\), proving optimality.

At \(K_{3,3}\) and \(t\ge3\), use its three disjoint perfect matchings with weights \(t-1,t-1,2\). Degrees are \(2t\) and each edge weighs at most \(t-1\). A mixed pair costs at least \(4t-2(t-1)>2t\); a mixed triple has at most two internal edges and costs at least \(6t-4(t-1)>2t\). Only singleton cuts are tight.

At \(K_{3,3}\) and \(t=2\), if there were twelve prefix edges every vertex would have degree four. A weight-two contact would then give a tight three-part partition separating its endpoints into singleton parts and all others into the third. No weight larger than two is allowed either by its endpoint 2-cut. But weight at most one on all contacts gives degrees at most three, impossible. For thirteen prefix edges use the physical weight matrix
\[
 \begin{pmatrix}2&1&1\\2&1&1\\1&2&2\end{pmatrix}.
\]
Its two degree-five vertices meet every weight-two edge. A two-vertex cut therefore weighs more than four. A mixed triple containing a degree-five vertex costs at least \(13-8=5\); without such a vertex its internal edges have weight at most one and its boundary is at least eight. All other triples are independent. Again only singleton cuts are tight. This gives the one-report excess, closing all cases.

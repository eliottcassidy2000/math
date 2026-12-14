# Erdős #600: the positive blowup correction is of order at least the square root of the edge count

Let \(F_b(n)\) maximize edges in an \(n\)-vertex graph in which every edge lies in at least one and at most \(b\) triangles. For \(m\ge3\), \(m\le n\le2m\), put \(t=n/m\), \(\delta=\min(t-1,2-t)\), and \(e=F_1(m)\). Then
\[
F_2(n)\ \ge\ t^2 e +\delta^2\left\lceil \frac{\sqrt{8e/3-7}-1}{8}\right\rceil-1/3.
\]
At any fixed interior dilation the positive correction is \(\Omega(\sqrt{F_1(m)})\), improving the earlier \(F_1(m)/m\) correction by a factor of order \(m/\sqrt{F_1(m)}\), which diverges by the triangle removal lemma. This does not show that the correction beats a rising normalized extremal profile, and [#600(i)](https://conjectures.io/problems/erdos600-erdos-600-parts-i) remains open.

## Pack by the structure of what is left

Use the [existing positive-fiber correction](https://github.com/eliottcassidy2000/math/blob/82fc58a7b169cbe16f10520ac62df39b007764be/research/erdos600_partial_blowup_positive_four_vertex_rounding_20261214.md). Its good block is an induced \(2K_2\) or \(P_4\), with its two disjoint edge pairs marked. Pack such blocks greedily to maximality. Write \(L\) for the number of blocks, \(U\) for their \(u=4L\) vertices, and \(H=G-U\). We claim
\[
e(G)/3\le {u\choose2}+u+1.
\]

In \(H\) there may be bare edges: a missing third vertex is accounting information, not a license to forget the edge. Every old triangle with at least two vertices of \(U\) is charged injectively to an edge in \(U\), at cost at most \(\binom u2\). Every old triangle with exactly one vertex in \(U\) is charged injectively to an edge of \(H\). 

If \(H\) is triangle-free, it is either edgeless or one complete bipartite component and isolated vertices. There cannot be two edge-bearing components (induced \(2K_2\)). A shortest odd cycle would be chordless and have length at least five, producing an induced \(P_4\); hence the edge-bearing component is bipartite. A missing edge between its opposite shores would give a shortest path of length at least three, again producing an induced \(P_4\). Every vertex of \(U\) can witness at most one edge of this complete bipartite component. If it touched both shores and one shore twice, its edge to a neighbor on the other shore would have two pages. Thus there are at most \(u\) one-marked triangles.

If \(H\) contains a triangle \(abc\), every vertex outside it has at most one contact to it by the cap-one condition. No edge \(xy\) is disjoint from \(abc\): it would need at least two cross contacts to each of \(ab,bc,ca\) by maximality, but the at most two contacts to \(abc\) count at most four times across those three pairs. Thus \(abc\) is the only triangle of \(H\). A one-marked triangle must use an edge of \(H\) incident to \(abc\). Its marked vertex has at most one contact to \(abc\), and that contact edge supports only one triangle. So again at most \(u\) triangles have exactly one mark. Counting the possible one unmarked triangle proves the claim.

Consequently \(e\le24L^2+6L+3\). Solving and using that \(L\) is integral gives the stated bound. The [concurrent maximal-matching proof](https://github.com/eliottcassidy2000/math/blob/9e6ce75810799a127cae29c55aaf2aca09c91d98/research/erdos600_partial_blowup_square_root_edge_bonus_20261214.md) obtains the same leading constant with an \(O(\sqrt m)\) subtraction. This direct maximal-block residual charge reduces the subtraction to a constant; it also applies to any maximal packing.

## Use the packing without changing the page count

Starting all copy weights at \(t\), give a good block a fair independent opposite \(\pm\delta\) adjustment on its two edge pairs. The weight sum is unchanged and all weights stay in \([1,2]\). For the edge score \(Q(x)=\sum_{ij\in E(G)}x_ix_j\), each block contributes at least \(\delta^2\) in expectation: its two own edges each gain \(\delta^2\), at most one cross edge loses \(\delta^2\), and cross-block terms have zero mean correction. The nonedge-pivot rounding from the linked proof loses at most \(1/3\), since the fractional coordinates left at the end form a clique of size at most three. The rounded weights are all one or two. Every edge copy keeps the old triangle witness, and its number of pages is exactly that witness's weight. This proves the estimate.

In particular if the first gap at \(n\) is at most \(B\), every eligible parent \(m\) satisfies
\[
 \frac{F_1(n)}{n^2}-\frac{F_1(m)}{m^2}
 \ge \frac{\delta^2\left\lceil(\sqrt{8F_1(m)/3-7}-1)/8\right\rceil-B-1/3}{n^2}.
\]
Even a dilation tending to an endpoint yields a diverging positive absolute correction whenever \(\delta F_1(m)^{1/4}\to\infty\). A parent with no smaller normalized density then certifies a diverging gap at its child size. No assertion is made that each order has such a parent.

## Checks and mechanism provenance

Replayed all 154 labelled cap-one graphs (including edgeless graphs) on 3–6 vertices, using the first greedy packing in edge-list order, and exhausted all clone subsets for 1,036 graph/order pairs. The checks were \(e\le24L^2+6L+3\) and \(3m^2Q_{\max}\ge3n^2e+3m^2L\delta^2-m^2\).

The [rooted size-change atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md) separates surviving fibers from bare views; the stable link for that mechanism is [the canonical card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/positive-fiber-four-vertex-rounding.md). The older [graceful square exchange](https://github.com/eliottcassidy2000/math/blob/cb7d7113a75fafe2ff9a79bd165daf46f4bc5864/05-knowledge/results/graceful_square_exchange_20261019.md) supplies the legal-versus-metric exchange distinction; the [polarity clone-trade archive](https://github.com/eliottcassidy2000/math/blob/623850f3e27a96e30c75949d2fad16b762ad09c3/05-knowledge/results/conjectures_io_clone_splits_clique_witnesses_20261129/README.md) supplies marked missing-witness accounting. Here that accounting is applied after maximal block packing, not after clone/delete surgery.

# Erdős #19: disjoint even-uniform loose cycles of any length

[Hadamard's balanced two-lane construction](https://github.com/eliottcassidy2000/math/commit/bc340c510f3674c560f379e5f574362e025f8d8c) packs all even-length uniform loose cycles. A two-edge asymmetric reflection prefix supplies the missing odd lengths when the uniformity is even. Consequently a linear hypergraph whose edges of size at least three form any vertex-disjoint family of **even-uniform loose cycles**, with possibly different even uniformities in different components, is \(n\)-edge-colorable on \(n\) vertices. Ordinary pairs are unrestricted. The proof uses no residue subgroup and works at prime as well as composite order. This is a restricted class, not the general Erdős–Faber–Lovász problem.

## The missing prefix

Let \(s\ge4\) be even. On the \(P=2s-1\) sites \(0,\ldots,2s-2\) use two edges:
\[
 \begin{aligned}
 A&=\{1,3,\ldots,s-1\}\ \cup\ \{s,s+2,\ldots,2s-2\},\\
 B&=\{0,2,\ldots,s-2\}\ \cup\ \{s-1,s+1,\ldots,2s-3\}.
 \end{aligned}
\]
They have size \(s\), meet just at \(s-1\), and cover the interval. They are reflected by colors \(2s-1\) and \(2s-3\), respectively. Their two unused sockets are the final consecutive sites \(r=2s-3\) in \(B\) and \(r+1\) in \(A\). Unlike the naive two centered parity lanes, these edges have different centers.

This can serve as the left bridge whenever the cyclic order has two consecutive edges of that same even size, a right bridge of size \(t\ge3\), and the two remaining paths have equal load \(\delta=\sum(|E|-1)\). The remaining paths can have different numbers and sizes of edges. Starting from \(r+\epsilon\), \(\epsilon=0,1\), place the lane edges as progressions of step two, advancing the socket by \(2(|E|-1)\) per edge. They reach the two consecutive sites \(r+2\delta,r+2\delta+1\). Use the \(t\) consecutive sites starting at the first of these for the right bridge. This packs an interval of \(L=2s+t+2\delta-3\) sites with no unused labels. Each progression touches its predecessor just at its starting socket; the lanes have opposite parity, and the two bridges touch them only at the prescribed ends.

Adjacent reflection colors differ by positive amounts strictly smaller than \(L\). The left bridge colors differ by 2. A first lane edge of size \(e\) has color gap \(r+2(e-1)\) from its left bridge. An internal consecutive lane pair has gap \(2((e-1)+(e'-1))\). A final lane edge of size \(e\) has gap \(2(e-1)+t-1-2\epsilon\) from the right bridge. These are all positive and below \(L\). When both paths are empty the left-to-right gaps are \(r+t-1-2\epsilon\), again in range. In particular an odd cycle of \(k\ge3\) edges, all of size \(s\), has two equal lanes of \((k-3)/2\) edges and is packed in exactly \(k(s-1)\) sites. The even lengths use Hadamard's one-edge left bridge; thus every component in the asserted family fills its own exact interval.

Translate these charts to disjoint intervals in the ambient \(\mathbb Z/n\mathbb Z\). The gap bound prevents any adjacent large-edge colors from coinciding modulo \(n\), and different cycles have no common vertex. Give each ordinary pair the sum of its two endpoint labels. At a vertex of a reflected large edge, the only possible pair of the same color would use its reflected partner, which lies in that edge; linearity forbids that pair. Ordinary pairs themselves have distinct colors at any vertex because labels are injective. Singletons, if permitted, can be assigned spare colors under the usual degree bound. This proves the claimed construction.

# For fixed swap order, integer recovery hits at the exact minimum-degree step

December 10, 2026. The dense random swap theorem reaches the min-degree window but allows a short process lag. In the sparse regime of **fixed swap order** \(r\), the hitting times are exactly equal with high probability. No six- or ten-label clique stencil is needed: a highly linked core plays the role of a virtual clique, while low-degree vertices are attached by an integral star induction.

Let \(r\ge1\) be fixed and let the edges of the graph on \(n\) labels arrive in uniformly random order. For each graph \(G\), let \(D_r(G)\) be the span over \(\mathbb Z\) of wedges of \(r\) disjoint allowed differences. Then with probability \(1-o(1)\),
\[
 \min\{m:D_r(G_m)=D_r(K_n)\}
 =
 \min\{m:\delta(G_m)\ge r\}.
\]
Consequently in the binomial model at \(p=(\log n+(r-1)\log\log n+c)/n\), the recovery probability tends to \(\exp[-e^{-c}/(r-1)!]\). This is a different regime from \(r/n\to\alpha>0\).

## 1. An exact integral attachment lemma

Suppose a graph on a core \(C\) and additional vertices \(L\) has all core edges, \(|C|\ge2r\), and every vertex in \(L\) has at least \(r\) core neighbors; edges within \(L\) are optional. Then it generates the full disjoint-swap lattice in order \(r\). Prove this by induction on \(|L|\), simultaneously for all orders satisfying the hypothesis. The case of no additional vertices is tautological.

Take the last added vertex \(v\), and a target matching wedge containing the pair \(v,w\); all other terms are already handled by the induction hypothesis. In its remaining \(r-1\) pairs there are \(2r-2\) labels. If they use every core neighbor of \(v\), some pair contains two such neighbors \(a,b\), since there are at least \(r\) of them. Replace its difference by \((e_a-e_z)+(e_z-e_b)\) with a core spare \(z\) outside the whole matching (there is one because \(v\) is not in the core and \(|C|\ge2r\)). In each of the resulting terms at least one named neighbor of \(v\) has been dropped. If a neighbor was already unused among the peripheral pairs, keep the term as it is. Thus in every term there is some core neighbor \(a\) unused by the peripheral wedge \(P\). If \(a=w\), the target first edge is legal already. Otherwise write
\[
 (e_v-e_w)\wedge P=(e_v-e_a)\wedge P+(e_a-e_w)\wedge P.
\]
The second term is an order-\(r\) wedge not using \(v\), so the induction hypothesis handles it. For the first, work on the previous graph after deleting \(a\): its core is large enough in order \(r-1\), and every old additional vertex still has at least \(r-1\) core neighbors. Apply induction to \(P\) there and wedge back the legal \(v,a\) edge. If \(a=w\) the same argument applies directly to the first term alone. All moves are integer sums and preserve the required vertex-disjointness.

Replace now the complete core by a core graph of vertex connectivity at least \(12r\). For each generator in the virtual complete-core graph, reserve the core endpoints of its already legal low-core edges (at most \(r\) vertices). Delete those reserved vertices temporarily. The remaining core is still at least \(10r\)-connected and therefore \(r\)-linked by [Thomas–Wollan](https://thomas.math.gatech.edu/PAP/klink.pdf). It supplies mutually vertex-disjoint paths between the prescribed core-core pairs (pad to \(r\) pairs if necessary). Expand each virtual difference as the telescoping sum along its path. Every resulting wedge uses allowed, disjoint edges, including the untouched low-core edges. Thus actual high core connectivity replaces the real clique without losing any integral factors.

## 2. The random core exists before the last deficient vertex disappears

Couple the process with independent uniform edge arrival times. Choose \(\omega\to\infty\) slowly, say \(\omega=\log\log\log n\), and use the two times
\[
 p_\pm=\frac{\log n+(r-1)\log\log n\pm\omega}{n}.
\]
Let \(L\) consist of vertices of degree below a fixed large constant \(D\) at \(p_-\), and \(C=[n]\setminus L\). Choose \(D>12r+12\), or any sufficiently larger fixed constant. The probability a named vertex has only \(D\) neighbors in \(n-O(1)\) trials at \(p_-\) is at most \(n^{-1}(\log n)^{O_D(1)}\). With probability \(1-o(1)\), no two vertices of \(L\) are adjacent or have a common neighbor even at \(p_+\). For a named potential edge or two-edge path at \(p_+\), first condition on those one or two arrivals; then ignore the bounded number of edges between its named vertices. The remaining degree counts for the two potential low endpoints at \(p_-\) are independent. A union bound over \(O(n^2)\) edges and \(O(n^3)\) paths, with their probabilities \(p_+\) and \(p_+^2\) and the two low endpoint bounds, gives \(o(1)\). The same single-vertex bound and Markov show the core has \(n-o(n)\) vertices.

At \(p_-\) every core vertex loses at most one neighbor to \(L\), so its core degree is at least \(D-1\). Suppose removing fewer than \(12r\) core vertices \(S\) disconnects it and take a smaller remaining component \(A\), \(|A|\le n/2\). Then every vertex in \(A\) has at least \(D-1-12r\) neighbors inside \(A\), and there are at most \(|A|\) edges across \(A\mid[n]\setminus(A\cup S)\) (they could go only to \(L\), at most one per vertex). Both properties together are improbable:

* For \(a=|A|\le n/(\log n)^2\), the first property requires at least \(ha\) internal edges for a fixed integer \(h\ge3\). A union bound is bounded per \(a\) by \([(en/a)(eap_-/(2h))^h]^a\), with impossible small \(a\) ignored. Since \(a/n\le(\log n)^{-2}\), the bracket is \(O((\log n)^{2-h})\); the sum is \(o(1)\).
* For \(n/(\log n)^2<a\le n/2\), the cross-edge binomial has mean at least \((1/2-o(1))a\log n\). Its lower tail at \(a\) is \(\exp[-(1/2-o(1))a\log n]\). Choosing \(A,S\) costs \(\exp(O(a\log\log n+\log n))\), so again the sum is \(o(1)\).

Thus the core at \(p_-\) already has the requisite connectivity, which remains true at later times.

## 3. The exact step and the limit

With high probability the minimum-degree-\(r\) hitting time lies between \(p_-\) and \(p_+\). For completeness, the expected number of degrees below \(r\) at these times is asymptotic to \(e^{\mp\omega}/(r-1)!\). The upper endpoint uses Markov; at the lower endpoint the second factorial moment is asymptotic to the square of the mean, since after conditioning the single shared edge, external degrees are independent and the present-edge case costs \(p_-=o(1)\). Hence a low vertex still exists at the lower endpoint.

At the hitting time every additional vertex has at least \(r\) neighbors, all in \(C\) by the separation event. The deterministic integral lemma and linkage now supply every unrestricted matching wedge at once. Earlier recovery is impossible: if a vertex has degree at most \(r-1\), put it and all its neighbors in a fixed \(r\)-subset. That subset's ambient exterior coefficient vanishes on every allowed matching wedge and is \(\pm1\) on an unrestricted one. Therefore the hitting times agree exactly, not just on the limiting scale. At fixed \(c\), the same factorial-moment argument for finitely many specified vertices gives a Poisson count of low degrees of mean \(e^{-c}/(r-1)!\) (condition on all their internal edges; the all-absent case has probability \(1-o(1)\) and the other tails are smaller). This yields the stated recovery law.

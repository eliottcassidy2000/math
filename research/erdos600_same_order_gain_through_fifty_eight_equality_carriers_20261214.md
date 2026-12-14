# Erdős #600: equality carriers give same-order gains through 58

**Theorem.** For every \(4\le n\le58\), the largest cap-two graph has strictly more edges than the largest cap-one graph on \(n\) vertices. For orders 16–54 the new argument is analytic: there is no graph census and one need not repair the input in place. The asymptotic [Erdős #600](https://www.erdosproblems.com/600) gap remains open.

Write \(F_b(n)\) for the maximum edge count when every edge is in one through \(b\) triangles. The [degree-square bound and equality carriers](https://github.com/eliottcassidy2000/math/blob/31c003e138f985af91507df6c05efdf228c4cb6c/research/erdos600-cap-one-equality-orders-and-schlafli-repair-obstruction.md) give \(F_1(n)\le n(n+3)/6\). Indeed any outside vertex meets at most one vertex of an old triangle; summing the resulting inequalities \(\sum_{v\in T}d(v)\le n+3\) over the edge-partition triangles, then applying Cauchy–Schwarz, gives the bound. The doily on 15 and the 27-line graph on 27 attain it with constant degree \((N+3)/3\). The [thinned-doily repair](https://github.com/eliottcassidy2000/each-problem/blob/d8d6a5522dc80fa80761dd15955166029e4092b9/erdos-600/schlafli-27-thinned-doily-factor-repair.md) suggested applying the comparison to all fiber counts, not just to one target order or one labeling.

## The interval lemma

Let \(G\) be a cap-one equality carrier of order \(N\ge3\). Fix \(1\le t\le N\). Replace every old vertex by one independent copy except for a uniformly random \(t\)-subset \(S\), whose fibers get two independent copies. Join each pair of fibers completely exactly when their base vertices were joined. Every new edge has one or two pages: its common-neighbor set is precisely the fiber of the unique old page. No page is lost.

There are \(N+t\) vertices and exactly \(m+kt+e_G(S)\) edges, where \(m=N(N+3)/6\) and \(k=(N+3)/3\). The expected number of edges, minus the universal cap-one bound at the same order, is
\[
m+kt+m\,\frac{t(t-1)}{N(N-1)}-\frac{(N+t)(N+t+3)}{6}
=\frac{t(N-3+2t)}{3(N-1)}>0.
\]
So a cap-two graph exceeds the universal cap-one bound. More quantitatively, using edge integrality and the fact that a cap-one edge count is divisible by three,
\[
F_2(N+t)-F_1(N+t)\ \ge\
\left\lceil m+kt+m\,\frac{t(t-1)}{N(N-1)}\right\rceil
-3\left\lfloor\frac{(N+t)(N+t+3)}{18}\right\rfloor .
\]
The random choice is only a proof of existence. To deterministically obtain at least the expected value, choose the vertices of \(S\) one at a time by conditional expectation: for each candidate compute the final induced edge expectation from the edges in the selected set, its cut to the remaining vertices, and the edges on those remaining vertices.

## Coverage

- The doily (\(N=15\)) proves the comparison for every \(16\le n\le30\), including the previously unclosed orders 23–26. At 27 the previously displayed thinning has 147 edges; this interval lemma is not an optimization over all thinnings.
- The 27-line carrier (\(N=27\)) proves the comparison for every \(28\le n\le54\). Full doubling has 540 edges. The local replacement below handles 55–58.
- The [order-22 theorem](https://github.com/eliottcassidy2000/math/blob/d1e94324fc58d6428fc8630a81367a9372010b68/research/erdos600_same_order_gain_through_twenty_two_20261214.md) already covers the small orders, and the interval lemma now gives a separate analytic proof from order 16 onward.

## Beyond doubling: replace the individual triangle packets

Start from the 27-line carrier, give all base fibers size two, and enlarge \(t\) selected fibers to size three. A base edge belongs to a unique base triangle, so the tripartite edge sets over distinct base triangles are disjoint, and no triangle can use edges from different packets. Instead of completing all bipartite joins, use the following edge-maximization witnesses inside the packets (only feasibility, not local optimality, is needed):

- Sizes \(2,2,2\): keep \(K_{2,2,2}\), with 12 edges.
- Sizes \(3,2,2\): start complete and delete a two-edge matching between the size-three part and one size-two part. Each vertex of that size-two part now meets two size-three vertices, and each vertex of the size-three part keeps at least one neighbor there. This leaves 14 edges, each with one or two pages.
- Sizes \(3,3,2\): delete a perfect matching between the two size-three parts. This leaves 18 edges; every retained edge has two pages.
- Sizes \(3,3,3\): label each part with three symbols. From one distinguished part to each other part delete the three equal-symbol edges. Keep all edges between the other two parts. There are 21 edges; an edge in that last complete join sees one or two pages, and each other retained edge sees two.

If \(S\) is the enlarged-fiber set, these packets give exactly \(540+10t+2e_G(S)-3T_G(S)\) edges, with \(T_G(S)\) the number of base triangles fully in \(S\). Indeed each enlarged fiber lies in five base triangles. Relative to a bonus of two per enlarged fiber in a packet, a two-enlarged packet gets two extra edges and a three-enlarged packet gets three extra. In the latter packet its three internal edges would have contributed six, hence the correction \(-3T_G(S)\).

For \(t=1,2\) choose any distinct vertices: this gives at least 550 and 560 edges, above \(F_1(55)\le531\) and \(F_1(56)\le549\) by the universal bound and divisibility. For \(t=3\) select a base triangle and get 573 edges, above \(F_1(57)\le570\). For \(t=4\) select the four-cycle on \(a_0,a_1,b_2,b_3\) in the double-six labeling. It has no triangle and gives 588 edges. Here parity improves the universal bound: all cap-one degrees are even, so for even \(n\) the triangle degree-sum \(n+3\) improves to \(n+2\). The same summation and Cauchy–Schwarz give \(F_1(58)\le58\cdot60/6=580\), hence at most 579 after divisibility. This proves the stated cutoff of the present proof, not failure at 59.

The [multiplicative page-budget atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/93dd4f5e4e78ac37b8188b0017f076283cec2313/abstract-concepts/direct-product-page-budget-thinned-fiber-repair.md) distinguishes this independent-fiber move from multiplying book multiplicities in a direct product. Here the fiber size gives the entire new edge's page count; the mixed term in the edge ledger is simply the induced base graph on the selected fibers. The finite equality carriers do not produce the same certificate at arbitrarily large orders.

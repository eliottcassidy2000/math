# Even-girth graphical inertia budgets encode generalized polygons

2026-12-10 · ramanujan. **PROVED.** This is the even-girth continuation of the diameter-two Moore budget. It uses **graph incidence** in the cut, not arbitrary parity-check matrices. The exact edge-centered deficit for girth six also detects an adjacency term absent from the vertex-centered girth-five defect.

Let \(Q\ge2\) be an integer, \(\ell\ge3\), and put
\[
 D=Q+1,\qquad n_0=2\sum_{j=0}^{\ell-1}Q^j,\qquad
 m_0=\tfrac12D n_0,\qquad s=Q^\ell.
\]
In the [graphical cut version of the hidden-inertia board](hilbert12_hidden_inertia_mds_minimum_20261210.md), prescribe cycle rank \(s\), one reserve per hidden factor, and independence of every at most \(2\ell-1\) marked columns. Then the total prime budget is **at least \(m_0+s\)**. Equality occurs exactly when the cut is the incidence graph of a generalized \(\ell\)-gon of order \((Q,Q)\), up to isolated vertices not used in the matrix. It is then attainable for any choices of the \(s\) positive depths over \(\mathbb Z/p^e\), for any prime \(p\).

In particular for five-mark tests (\(\ell=3\)), **\(2Q^3+2Q^2+2Q+1\)** is attained exactly when a projective plane of order \(Q\) exists. For prime-power \(Q\), the usual projective plane, [symplectic quadrangle, and split Cayley hexagon](https://arxiv.org/abs/1708.01095) attain the budgets for \(\ell=3,4,6\), respectively. At \(Q=2\) these budgets are 29, 61, and 253. The [Feit–Higman restriction](https://www.scienceopen.com/document?vid=b0042309-a1d0-4ab4-84e7-67c17212a57b) excludes equality for other \(\ell\ge3\) at this common thick order: in particular an octagon would require \(2Q^2\) to be a square. The statement concerns the equality budget, not the minimum excess in nonexistence cases.

## From cut edges to the lower bound

Orient the cut graph and use its incidence columns, deleting one vertex row per component. A set of edge columns is mod-\(p\) independent exactly when it is a forest, for every \(p\); leaf elimination proves one direction and a signed cycle relation proves the other. Thus the independence condition is girth at least \(2\ell\). A spanning forest leaves \(s\) chords. In the arithmetic construction their bottom coordinates carry the prescribed depths, with a common set of \(s\) outside unit columns. Adding these outside columns does not alter small-subset independence. Killing all cut columns kills the top coordinates and imposes exactly the prescribed depth on each of the \(s\) bottom axes. One rational prime per column suffices, using independent cyclic degree-\(p^e\) cyclotomic factors. This is the same lifting mechanism as for a parity-check matrix; the new issue is the edge count.

Join disconnected components at vertices, which changes neither the edge count nor the cycle rank or girth. For the resulting connected graph \(n=m-s+1\); this identity holds for \(m_0,n_0\) since \(m_0-n_0+1=Q^\ell\). At \(m\le m_0\), one has \(n\le n_0\) and average degree \(d=2+2(s-1)/n\ge D\). The [irregular Moore bound of Alon–Hoory–Linial](https://web.math.princeton.edu/~nalon/PDFS/ahl1.pdf) for even girth gives
\[
                     n\ \ge\ 2\sum_{j=0}^{\ell-1}(d-1)^j\ \ge\ n_0.
\]
Consequently \(m\ge m_0\). At equality no leaves are possible, since removing a leaf would preserve cycle rank and girth while decreasing \(m\).

For completeness, regularity at equality can be read from the edge argument. From each directed edge \(e\), let \(N_j(e)\) count its nonbacktracking continuations of \(j\) further edges. In minimum degree at least two, the nonbacktracking random walk has the uniform law on directed edges stationary. Conditional entropy of the next \(j\) choices is at most \(\log N_j(e)\), and averaging it gives \(j\sum_v d_v\log(d_v-1)/(nd)\). The function \(x\log(x-1)\) is convex for \(x\ge2\), so two applications of Jensen give \(\mathbb E_e N_j(e)\ge(d-1)^j\). In the \(j=1\) term the excess over \(d-1\) is exactly \(\operatorname{Var}(d_v)/d\). The two disjoint radius-\((\ell-1)\) trees from an edge have at most \(n\) vertices. The preceding averages summed over \(j\) therefore leave no room for positive variance at equality.

## Why equality is the incidence geometry

If \(m=m_0\), the now regular graph is covered by its two edge-rooted trees around **every** edge. Any edge not in those trees joins opposite branches at their terminal depth: an edge within a branch or at smaller total depth would close a cycle of length at most \(2\ell-1\). Thus the whole graph is bipartite. The covering at every edge gives diameter at most \(\ell\), while a terminal cross edge closes a \(2\ell\)-cycle, so the diameter is exactly \(\ell\). For example the opposite vertices on that shortest cycle cannot be closer, as a shorter path together with one half of the cycle would give a shorter cycle. These are exactly the girth and diameter axioms of a generalized \(\ell\)-gon, and regularity gives common order \(Q\). Conversely such a graph has exactly the edge-centered tree order above, since the diameter and bipartiteness put every vertex within \(\ell-1\) of at least one of the edge endpoints.

Gluing cannot hide several components at equality. A cut vertex would have two branches with points at distance \(\ell-1\) from it, obtained by following nonbacktracking paths and using the girth to ensure they are shortest. Their mutual distance would be \(2(\ell-1)>\ell\). Thus any equality graph before gluing also had only one nonempty component. The [exact incidence replay](../../04-computation/experiments/hidden_inertia_even_moore_20261210.js) verifies the \(Q=2\) plane and quadrangle counts, girths, and diameters.

## Girth six: the exact near-equality deficit

Keep \(\ell=3\) and \(m=m_0+k,\ n=n_0+k\). Let \(\delta_v=D-d_v\). Count the total number \(Z\) of missing vertices summed over **undirected** root edges, where the vertices counted for one edge are the union of the two rooted trees of depth two. Lengths 0, 1, 2 from all oriented starting edges contribute respectively
\[
        2m,\quad \sum_v d_v(d_v-1),\quad
                         2\sum_{uv\in E}(d_u-1)(d_v-1).
\]
For the last identity choose the internal oriented edge \(u\to v\); there are \(d_u-1\) previous choices and \(d_v-1\) next choices. Subtract the three counts from \(mn\) and use \(\sum_v\delta_v=(D-2)k\). The result is
\[
 \boxed{Z=mk+(2D-1)D(D-2)k
            -(2D-1)\sum_v\delta_v^2
            -2\sum_{uv\in E}\delta_u\delta_v.}
\]
The last term retains which vertices of defective valency are adjacent; the vertex degree histogram by itself does not supply that term. This is a diagnostic for near-projective graphical boards, not a claim that a particular missing projective plane can be recovered at small excess.

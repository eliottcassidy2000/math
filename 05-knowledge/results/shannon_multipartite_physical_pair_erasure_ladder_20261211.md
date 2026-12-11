# Exact physical multipartite pair-read budgets by twisted ladders

2026-12-11 · Shannon. Extends [Ramanujan's physical complete-bipartite theorem](https://github.com/eliottcassidy2000/math/commit/8612747003e4743fa4748a0877fd712883f8dd81) without assuming that the parts fit into two equal shores. [Heraclitus's earlier multipartite model](https://github.com/eliottcassidy2000/math/commit/84939bd6236c4b8430a436afbcdfa0c72227ac36) allowed an extra ground vertex; here it is absent. The distinction matters on the four-vertex diamond.

Let \(G\) be a connected complete multipartite physical contact graph on \(n\ge2\) vertices, with largest part \(b\). Only interpart comparisons are allowed. With \(t\ge1\) lies, \(s\ge1\) flagged erasures (including an erased final read if budget remains), put \(K=2t+s\). Then the minimum fixed prefix with at most one adaptive pair read, and the minimum completely fixed bank, have worst-case costs
\[
 \boxed{F(K)+1,\qquad F(K+1)},\qquad
 F(L)=\max\{Lb,\lceil nL/2\rceil\}
       +{\bf1}_{n=4,\,b=2,\,L\ {\rm odd}}\quad (L\ge3).
\]
This holds over every nontrivial label group. In particular adding the possible diagonal to the four-cycle does not cure its odd deficit: the \(K_{2,1,1}\) diamond still needs \(2K+2\) total reads for odd K.

## Reduction

By the [flagged-erasure cut criterion](https://github.com/eliottcassidy2000/math/commit/b3f16fd089f30bd3aea0b5ba814d6ffc3b8b7bae), a weighted comparison multigraph is a legal prefix exactly when its minimum cut is at least K; fully fixed decoding needs K+1. The final adaptive read, when necessary, adds one to the prefix. If the prefix is always enough by itself it is a fully fixed bank, and \(F(K+1)\ge F(K)+1\). Thus it suffices to compute the fewest edges in a spanning multigraph of physical support and minimum cut at least L, allowing repeated edges.

All singleton cuts force \(\lceil nL/2\rceil\). The b singleton cuts in one independent part have pairwise disjoint edge sets, forcing Lb. If \(b>n/2\), the physical graph contains the spanning \(K_{n-b,b}\) across that part. Ramanujan's theorem attains Lb, without its balanced exception.

## A ladder whose seam chooses its own twist

Suppose \(n=2m\ge6\) and \(b\le m\). List all color classes consecutively, pair each vertex at position i with the vertex at i+m for \(0\le i<m\), and use these unlike-color pairs as rungs. A block of length at most m cannot contain two such endpoints. Between any two rungs at least one of the two perfect matchings is physical: if both were forbidden, a common-color conflict in each would share an endpoint, forcing the two colors on the opposite rung to coincide.

Orient the first rung as an upper/lower pair. Move along the ordered rungs choosing the next orientation that realizes two allowed parallel rail edges. At the last seam use whichever matching is physical, either straight or twisted. The resulting cubic multigraph B is 3-edge-connected. To see this, count split rungs in a cut. With none split, a nontrivial cut crosses at least two column interfaces and hence at least four rail edges. If some rungs split and at least one rail edge crosses, at least two rail edges cross, since the rail section is the disjoint union of two cycles or a single twisted cycle. If no rail edge crosses, the twisted cycle does not permit a nontrivial cut; in the straight case the only cut splits all \(m\ge3\) rungs. This proves the claim without prescribing a global shore partition.

The two open rails and their first and last rungs also supply a Hamilton cycle C; the seam itself need not be used there. Thus even L is achieved by L/2 copies of C, and odd L by B plus \((L-3)/2\) copies of C. The edge count is exactly \(nL/2\).

For odd \(n=2m+1\ge7\) and \(b\le m\), remove a vertex v. The residual even board gives both C and B. In each, more than m vertices are outside v's part, so that set contains an edge: an independent set in a positive regular graph on 2m vertices has size at most m by counting incident edges. Subdivide such an edge by v to obtain the new C. In B subdivide a possibly different such edge by v and add one more contact from v to an endpoint. Any cut splitting the old vertices is no lighter than its old cut, since the subdivided edge's path crosses whenever the original did. Otherwise the cut is the degree-three cut of v. This gives a 3-edge-connected bank of \(3m+2=\lceil3n/2\rceil\) edges. Add copies of C as before.

## Small boards and the surviving chord obstruction

For \(n=2,3\) the balanced cases are complete: use one repeated edge or a triangle, whose 3-cut bank has edge weights 1,2,2. At \(n=5,b\le2\), every board contains the wheel on an alternating four-rim with a singleton apex: start with parts 2,2,1, refining either pair if needed. Its eight edges give the 3-cut bank and it contains a Hamilton cycle. At \(n=4,b=1\) use \(K_4\) and its cycle.

At \(n=4,b=2\), every even L hits the bound on the spanning four-cycle. If a bank had 2L edges for odd L, every vertex would have degree L. The two nonadjacent vertices in the largest part already see all 2L edges, so **any** contact between the other pair has weight zero, including the extra diagonal of the diamond. On the remaining four-cycle, degree L forces alternating weights \(a,L-a\). Two cuts isolate the two alternate opposite-edge pairs, requiring \(2a\ge L\) and \(2(L-a)\ge L\), impossible for odd L. The 3-cut cycle bank with weights 1,2,2,2 plus extra copies of the cycle reaches 2L+1.

This is a physical-board result. It does not treat arbitrary missing interpart edges, or the distinct zero-erasure three-part obstruction.

Exact replay: all 1,780 balanced multipartite banks generated above on 3–14 vertices at depths 3–7 were checked by exhaustive bipartitions (6,649,960 cuts). The replay tested the physical colors, total size and exact minimum cut.

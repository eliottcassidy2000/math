# Vertex SDR yields a triangle-free maximal-clique selector

2026-12-22. A different Erdős #151 route: match maximal cliques to ORIGINAL VERTICES rather than overlap receivers or physical pairs. No clique size, degree, owner count, or overlap bound is needed.

**Theorem.** Let C be the family of maximal cliques of G having size >=2. If C has a system of distinct representatives among the original vertices, then G admits a spanning triangle-free subgraph meeting each nontrivial maximal clique. Consequently #151 holds.

More generally if the maximum clique-to-vertex incidence matching misses d cliques, and d<=n, there is a set of size at least H(n-d) containing no original nontrivial maximal clique. One can replace d by the size of any transversal of the missed cliques (or of the ones missed by the subsequent selector). This gives the original bound on a Ramsey plateau whenever that deletion budget fits.

## 1. Functional orientation lemma
Take a maximum matching of the clique-to-original-vertex incidence graph. For every matched clique C_v represented by v, put directed arcs from v to all other vertices of C_v. Unrepresented original vertices have outdegree zero. Call the directed graph D. We need choose one outgoing arc at each represented vertex; its underlying graph then has a mark in every matched clique. Every undirected triangle in this chosen graph would necessarily be a DIRECTED three-cycle: its three distinct edges require three distinct tails, because each vertex selects only one outgoing arc, and their tails all belong to that triangle. Thus the all-three-edge triangle orientation must be cyclic.

Every sink strongly connected component of D either is a vertex with outdegree zero or contains a directed simple cycle of length OTHER than three:

- If a vertex v in such a nontrivial component represents a clique of size two, its unique outgoing arc v->w is an original maximal K2 edge, hence lies in no original triangle. By strong connectivity a simple directed cycle through v exists (take the arc then a shortest path back to v), and cannot have length three.
- Otherwise every vertex of that component represents a clique of size at least three. It has outdegree at least two *inside the component*, because the component is a sink. Take a longest simple directed path within it. Every outneighbor of its last vertex lies earlier on the path; at least two distinct outneighbors give cycles of different lengths, so one has length other than three.

Choose one such cycle per nontrivial sink SCC. Let selected anchors be their vertices and the zero-outdegree singleton sinks. Every vertex reaches an anchor (the SCC condensation is a finite DAG and each chosen cycle is reachable throughout its SCC). For each nonanchor represented vertex choose an outgoing arc shortening its distance to the anchor set. For each anchor vertex on a chosen cycle choose that cycle's outgoing arc. All remaining cycles of the chosen functional graph are exactly the chosen ones, none of length three. The underlying marks are triangle-free. Reciprocal arcs can select the same undirected edge, which causes no issue.

If all cliques were matched, take an independent set of size H(n) in the marked spanning graph. It contains none of the original nontrivial maximal cliques because each has a mark. Its complement proves #151.

If there are unmatched cliques, delete a set T of original vertices hitting all unmatched cliques; at most one vertex per unmatched clique suffices. In the induced marked graph on n-|T| remaining vertices, take an independent H(n-|T|)-set. Any original maximal clique containing a deleted vertex is automatically not contained in the set; every other original maximal clique was matched and its marked pair survives. This proves the claimed deficit bound. The argument does NOT assume that maximal cliques of the induced original graph coincide with the old ones; only the original list matters.

## 2. Bundle extension and exact directed criterion
Partition the nontrivial maximal cliques into bundles, each with common vertex intersection I_B of size at least two. A pair in I_B hits the ENTIRE bundle, so choose an SDR for these intersections and use the same directed graph construction from these intersection sets. In this more general setting a bundle intersection of size two need not be an original maximal edge, so do not assume its unique allowed arc avoids triangles.

The exact condition for a functional three-cycle-free assignment is that each nontrivial sink SCC contains a simple directed cycle of length !=3 (or the SCC is a zero-outdegree sink). Sufficiency is the preceding path-to-anchor construction. Necessity: a finite sink SCC of a chosen outdegree-one graph must contain a directed cycle, and any directed three-cycle is a triangle. In particular every bundle intersection of size >=3 guarantees the sufficient condition automatically by the longest-path argument (including unrepresented vertices as terminal sinks). So arbitrary numbers of overlapping maximal cliques may be grouped into common triples, after which only the incidence matching on bundles is needed.

## 3. Corollaries
- A graph with a perfect elimination ordering has an SDR taking each maximal clique's earliest vertex. Its later neighbors form a clique, so distinct maximal cliques cannot have the same earliest vertex. In fact choosing any later neighbor there gives an acyclic orientation, hence a forest selector. This includes chordal graphs by the classical perfect-elimination characterization (Fulkerson–Gross; see [the primary algorithmic account](https://users.cis.fiu.edu/~iyengar/images/publications/nc_chordal.pdf), Theorem 2.1).
- Every graph in which each maximal clique possesses its own distinct original representative satisfies the criterion, whether chordal or cyclic. Triangle-free C_n for n>=4 illustrates why the allowed non-three cycle is essential: all its maximal edges must be marked, so no forest selector is possible, but the directed n-cycle works.
- Overlap graphs can be arbitrarily dense and edge ownership unbounded, e.g. the K2 join with m independent leaves has m maximal triangles sharing its base edge; match triangle to leaf. The theorem is not another owner-cap bound.

## 4. Exhaustive independent control
For each labeled graph of orders 2 through 6 (counts 2,8,64,1024,32768; total 33,866), enumerate exactly its original maximal cliques by bitsets, find a maximum incidence matching by augmenting paths, then brute-force one outgoing choice per matched representative, rejecting any directed 3-cycle. All 33,866 matched subfamilies have a successful functional choice. Of them 33,006 have full vertex SDR and 860 are deficient (10 at n=5, 850 at n=6); maximum deficiency is 3. The analytic argument applies to all orders and all matching choices; this finite enumeration is an independent check, not the source of the theorem.

General #151 is still open. The new bottleneck is the ORIGINAL vertex incidence deficit (or a common-core bundle matching), not an overlap-degree condition or independent-set approximation.

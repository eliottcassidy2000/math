# Erdős #151: the K4-free case through the tenth Ramsey plateau

**Theorem (partial result, 2026-12-12).** For every K4-free graph G of order n with H(n) ≤ 10, there is a set of H(n) vertices containing no maximal clique of size at least two. Here H(n) = max{k : R(3,k) ≤ n}. In particular this proves the K4-free case on both 40 and 41 vertices, without deciding R(3,10), and on every order below R(3,11). The result does not address general graphs at this range. It is analytic after the finite link catalogue in Bikov's Theorem 8.2.

The new step is a conserved *edge page defect*. The order-40/41 [local price and core reductions](https://erdosproblemaday.com/day/151-k10-the-core-is-locally-wagner) had left the two-degree-nine case as an unresolved graph search. The [three-page triangle certificate](https://github.com/eliottcassidy2000/math/blob/95c3efcbc81cbb4c01e9ab8dbe70942cd303da24/research/lagrange_erdos151_three_page_triangle_core_20261212.md) eliminates the cubic obstruction. We prove that its only possible higher-page edge cannot occur in a smallest counterexample.

## 1. Price and minimality in the host

Write s(G) for the maximum size of a set containing no nontrivial maximal clique. For any induced subgraph J of G, such a set in J is such a set in G: a maximal clique of G entirely in J is maximal in J. Every N_G(v) is safe (its cliques extend by v), so s(G) ≥ Δ(G).

If there is a counterexample in the stated range, take a K4-free one of smallest order n and set h=H(n). Minimality gives n=R(3,h), since otherwise deletion of one vertex leaves the same H. Also Δ(G)≤h−1.

For v∈V(G), let P_v be G[N_G(v)] with its isolates removed and put t(v)=d_G(v)−α(P_v). Since the link is triangle-free, t(v) is the minimum size of a set D_v⊆N_G(v) hitting every maximal clique of the link, including isolated vertices. If u,v are nonadjacent, any safe set in G−({u,v}∪D_u∪D_v) remains safe when u and v are added: a maximal nontrivial clique containing exactly one of them would have its other vertices forming a maximal clique in that vertex's link. Thus minimality implies
\[
t(u)+t(v)\ \ge\ n-1-R(3,h-2)
\]
for h≥3. Indeed if n−2−t(u)−t(v)≥R(3,h−2), the smaller graph would supply h−2 vertices and the two roots finish. The Ramsey values used below are [R(3,7)=23](https://doi.org/10.1016/S0021-9800(68)80012-8), [R(3,8)=28](https://doi.org/10.1002/jgt.3190160111), [R(3,9)=36](https://doi.org/10.1016/0095-8956(82)90055-7), and [40≤R(3,10)≤41](https://arxiv.org/abs/2401.00392). For h=9 or h=10 the right-hand side is at least 11. Hence X={v:t(v)≤5} is a clique in G and has at most three vertices.

## 2. Every high page must join the two degree-nine vertices

If G has a red/blue triangle-free-in-both-colors edge coloring, then the red edges plus all edges on no G-triangle form a triangle-free spanning subgraph meeting every nontrivial maximal clique in an edge. Its independent sets are safe in G. Thus G arrows triangles. Take an inclusion-minimal arrowing subgraph C of G. It has no edge outside triangles. By [Bikov, Theorem 8.2 and Figure 13](https://arxiv.org/pdf/1604.03716#page=19), δ(C)≥8; this already rules out h≤8. Therefore d_C lies in {8,9} and the preceding bound on X applies.

For a C-edge e write p(e) for its number of C-triangles. An edge with p(e)≥4 has both endpoints in X: at either endpoint, the common neighbors of the edge are nonisolated vertices of P_v independent even in G, since G is K4-free. Moreover every C-vertex of degree nine belongs to X: its nine C-neighbors are all nonisolated in P_v, and the triangle-free graph they induce has independence at least four by R(3,4)=9. The handshaking lemma therefore gives zero or two degree-nine vertices, since |X|≤3.

The same Bikov catalogue says an eight-vertex core link containing a degree ≥4 has exactly two such vertices, both degree four and nonadjacent. They share at least two neighbors (the union of their four-element neighborhoods lies in the other six vertices). If v had degree eight and belonged to a high-page edge, these two link vertices would both be high-page neighbors of v and therefore belong to X. An edge between them in G would create a K4 with v and one of their common link neighbors, so it cannot exist. This contradicts that X is a clique. Thus if a high page exists it is unique, the edge ab joining the two degree-nine vertices a,b.

## 3. The page budget and parity exclude ab

By [Seymour's theorem](https://doi.org/10.1093/qmath/25.1.303), a minimal non-2-colorable hypergraph has at least as many hyperedges as vertices. In the triangle hypergraph of C, a minimal non-2-colorable subfamily must use every C-edge, or else C minus that edge would still arrow. Therefore |T(C)|≥|E(C)|. With k=p(ab)≥4 and
\[
D=\sum_{e\ne ab}(3-p(e)),
qquad
0\le k-3-D=3(|T(C)|-|E(C)|),
\]
the defect D is small and is constrained modulo three.

If k≥6, let S=N_C(a)∩N_C(b) and A=N_C(a)\setminus(S∪{b}). The k vertices of S are independent and |A|=8−k. The number of incidences between A and S in the link at a is at most 3(8−k), because p(ay)≤3 for y∈A. Summing p(az)=1+|N_C(z)∩A| over z∈S gives a deficit of at least 5k−24 on these az edges. The same bound holds on the distinct bz edges. Hence D≥2(5k−24)>k−3, impossible.

If k=4, then D=1 by the congruence, so the only deviations from page three are ab at page four and one edge f at page two. At every vertex in C the sum of incident page counts is even, since it counts its triangles twice. With 3d_C odd only at a,b, the mod-two boundary of the deviating edge set must be {a,b}. The edge ab already supplies this boundary, so f would have empty boundary, impossible in a simple graph.

If k=5, then D=2. The edge ab has even defect and supplies no boundary. A single page-one edge also has even defect and cannot supply the required boundary {a,b}. Consequently the only low-page edges are two page-two edges ax and xb for a common vertex x, of degree eight. The link at x would thus have exactly two degree-two vertices (a,b), adjacent in the link via ab, and six degree-three vertices. Bikov's Figure 13 excludes this: the only link with that degree multiset is his N8.5, and its degree-two vertices are not adjacent.

For reproducibility, the seven link graph6 strings in the order of the [external core audit](https://erdosproblemaday.com/day/151-k10-the-core-is-locally-wagner) are shown below. In Bikov's numbering their order is 1,4,6,2,3,5,7. Reading bits in graph6 order (0,1),(0,2),(1,2),… verifies both link facts used above directly.

```text
G?`F`w  G?bF`w  G?rF`w  G?q`qg  GCQb`o  GCR`r_  GCrb`o
```

## 4. The cubic certificate finishes

All C-edges have page ≤3. Seymour now forces page exactly three on every edge, since any deficit would give |T(C)|<|E(C)|. Its triangle–edge incidence graph is cubic and has girth at least eight: two distinct graph triangles cannot share two edges, and three sharing distinct edges pairwise would make a K4. By [Choi–Kwon–Park, Corollary 6.2](https://arxiv.org/pdf/2609.33902#page=21), every such 3-configuration has a blocking set, equivalently a 2-coloring of the edges of C with no monochromatic triangle. This contradicts arrowing.

**Boundary of the argument.** This closes the K4-free h=10 branch, not Erdős #151. If the host contains K4, triangle incidence may already have 6-cycles and the common-neighbor independence forcing the high-page endpoints into X is lost. At h≥11 the Ramsey-price and degree-nine restrictions also need replacement. The page-defect argument itself uses only the two catalogue facts, the clique confinement, and the mod-two boundary identity.

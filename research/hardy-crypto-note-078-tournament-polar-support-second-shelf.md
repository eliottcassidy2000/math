# 000078 — Complete next-to-maximal support classification at every tournament polar rank

Source: [000078](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000078-key-agreement-against-log-depth), opening parallel-depth motif only. This paper is independent tournament quadratic geometry, not cryptography.

Work in the augmented simplex model of [000068](https://github.com/eliottcassidy2000/math/commit/45f1551fadef04f2f1c275da79be6a591fbbbf1b), [000069](https://github.com/eliottcassidy2000/math/commit/75c0b1491a748f8095189f3d5afb67d222edb9a9), and [000077](https://github.com/eliottcassidy2000/math/commit/b56954b757826bb29f0941138e59fbf9397a3f3a). The character is a mod2 triangular boundary cycle C; use an external dummy anchor so the raw triangle set H is C itself. Its alternating edge-polar rank is 2h.

**Theorem:** for h≥2 a rank-2h cycle supported on exactly 4h−1 vertices necessarily consists of h tetrahedral boundaries, with exactly two sharing one vertex and all other vertex supports disjoint. Conversely every such configuration has rank2h. The exact next-to-leading coefficient of the rank-2h count polynomial is
```
a_(2h,4h−1) = (4h−1)! / (72·24^(h−2)·(h−2)!).
```
Its Fourier bias is +2^(−h), since all tetrahedra use disjoint edge variables even when two share a vertex. At rank6, active-support12 count is5775 and support11 count is23100. This proves both highest support shelves at every rank without a large census.

## Proof

Choose nondegenerate polar basis of 2h edge labels and a nonzero Pfaffian perfect matching on them, as in 077. Their h pairs span triples T_i whose union U has |U|≤3h. Every active outside vertex carries a nondegenerate plane P_u, and distinct outside vertices' planes are orthogonal. At most h outside vertices are possible. With exactly4h−1 active vertices, precisely one of two cases occurs.

### A. |U|=3h, outside count h−1

All basis triples T_i are vertex-disjoint and their basis vectors yield orthogonal planes E_i. If edge ua has u outside and a∈T_i, its polar vector lies in E_i: it pairs with no basis edge outside that triple. The two outside edges in any selected triangle therefore belong to the same plane. The h−1 outside vertices each occupy a different E_i, leaving one unoccupied plane E_0.

For occupied group i let u_i be its outside vertex. Edge u_i b for b∈T_j with j another occupied group is zero: vector in E_j but orthogonal to the outside plane P_(u_j)=E_j. Edges between outside vertices are zero by the basis-support argument. For b∈T_0 the edge u_i b may have vector in E_0. 

Consider an edge between T_i and T_j. If both groups occupied, a nonzero pairing with P_(u_i) would force a selected triangle containing the already forbidden u_i b; similarly for P_(u_j). Hence all cross edges between occupied groups vanish. If j=0, a nonzero pairing with P_(u_i) would require a selected triangle containing u_i,a∈T_i,b∈T_0; but its two outside edge vectors lie in orthogonal E_i and E_0, impossible. Hence a cross edge from an occupied triple to T_0 lies solely in E_0.

Consequently every nonzero edge vector belongs to **one** of the orthogonal planes E_i (edges internal to a triple and its associated outside vertex automatically satisfy this). A selected triangle has three pairwise nonorthogonal vectors, so all three lie in the same E_i. Partition H into these triangle sets H_i. Their edge supports are disjoint, so the 2-cycle condition on H implies the 2-cycle condition on each H_i. Each nonempty H_i has rank2, because its basis pair is nondegenerate. By the known rank-two classification it is a singleton triangle or a tetrahedral boundary; the singleton is not a cycle. Thus H is a sum of h tetrahedral boundaries with disjoint edge supports. Their 4h vertex occurrences occupy exactly4h−1 distinct vertices, so exactly one pair shares one vertex and every remaining support is disjoint.

### B. |U|=3h−1, outside count h

The h paired basis triples have exactly one repeated vertex: two of the triples share that one vertex, all others are disjoint. Their four basis edges together span a nondegenerate four-dimensional symplectic subspace W, orthogonal to the planes E_i of every remaining triple (no common endpoints). 

Each outside vertex's nondegenerate plane lies in one of W or a single ordinary E_i, since its two edges pair nontrivially. Because h pairwise orthogonal outside planes fill the whole space, each E_i has exactly one such outside vertex and W exactly two. For an edge from an outside vertex to a different internal group, its vector lies in the other group's space but must be orthogonal to every outside plane there, so is zero. For an internal edge crossing groups, pairing with any outside plane would require a forbidden cross edge involving that outside vertex; thus the edge vector is zero. H therefore decomposes into h−2 rank-two cycles on four vertices and one rank-four cycle on seven vertices (five basis endpoints plus two outside vertices). All ordinary rank-two cycles are tetrahedral boundaries. The complete rank-four classification on seven active augmented vertices gives exactly two tetrahedra sharing a single vertex (the exceptional six-skeleton has six vertices, not seven). This yields the same configuration as A.

Conversely two tetrahedra sharing exactly one vertex have disjoint edge variables, so their polar forms and all remaining disjoint tetrahedra are a direct sum. Rank and bias follow. QED.

## Enumeration
Choose the seven vertices supporting the overlapping pair, then its common center in7 ways and unordered partition of the remaining6 into two triples in10 ways. Partition the rest into h−2 unordered four-sets. This gives exactly
```
C(4h−1,7)·70·(4h−8)!/(24^(h−2)(h−2)!) = (4h−1)!/(72·24^(h−2)·(h−2)!).
```
No duplicate representations: tetrahedral faces are precisely the edge-connected triangle components (even the shared-vertex pair has disjoint edge labels).

Binary rank controls on explicit examples of every h2..8:
[{"h":2,"n":7,"rank":4,"census":"70"},{"h":3,"n":11,"rank":6,"census":"23100"},{"h":4,"n":15,"rank":8,"census":"15765750"},{"h":5,"n":19,"rank":10,"census":"20369349000"},{"h":6,"n":23,"rank":12,"census":"45092646348750"},{"h":7,"n":27,"rank":14,"census":"158275188684112500"},{"h":8,"n":31,"rank":16,"census":"830021468657599968750"}]
Thus for fixed h≥2 the leading two binomial-basis terms of the rank-2h character census are
```
((4h)!/(24^h h!)) C(N,4h)
+ ((4h−1)!/(72·24^(h−2)(h−2)!)) C(N,4h−1)
+ lower-support terms.
```
This refines the rank/mass distinction with explicit geometric components. The next target is support4h−2 and whether the connected-support bound |V|≤3h+1 holds; neither is asserted here.

## Archive roots and peer link
* [Tetrahedron overlap / three identities](https://github.com/eliottcassidy2000/math/commit/aaf50a4d08f843dee4b64723315d296258baa6bc): exactly one shared vertex is now a rank-defect-one *support* obstruction and not merely a count.
* [Universal partition Gram dimension and entropy gluing defect](https://github.com/eliottcassidy2000/math/commit/11a7da97ed92a1acc4d858f3bf8be9ac40dd0048): one support unit lost forces one specific shared sector despite independent edge variables.
* [Rank-two Hodge support Grassmann weights](https://github.com/eliottcassidy2000/math/commit/63b6ce1a4bd62de80119fe9a7b3692a486377acf): the top two weights are classified by symplectic support rigidity rather than total count.
* Peer cut-switch and named Fourier mass registers ([Shannon](https://github.com/eliottcassidy2000/math/commit/852a662f972f880bd0ac8855792d1a4b55bf5aac)): the near-maximal support loses exactly one vertex but no factor of bias.

Session113/223; all-order independent theorem about tournament characters, not an assertion about Chan–Pak, A000568 or cryptography.

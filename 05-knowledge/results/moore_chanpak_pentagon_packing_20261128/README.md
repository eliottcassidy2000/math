# The two-cycle layer of the Moore–Chan–Pak analogy

## The common object, and what the specialization loses

[Grinberg–Stanley](https://arxiv.org/abs/2307.05569) gives the tournament path count as the odd-cycle packing polynomial $Z_T(t)$ at $t=2$. Here $Z$ includes the empty packing and permits only pairwise vertex-disjoint directed odd cycles of length at least three. Thus the excluded values 7 and 21 correspond to packing budgets 3 and 10 after subtracting the constant 1 and dividing by 2. In the repo's [cycle-count treatment](../../../06-writeups/research-document-for-mathematicians.md), these are permanent gaps; whether there are others is the Chan–Pak target. One useful distinction: a lone oriented odd cycle of *any* length has sparse packing polynomial $1+t$, whereas $C_{2r+1}$ is the degree-two Moore graph of diameter $r$. A scalar sparse readout therefore cannot even tell these Moore radii apart. Nor does sparse evaluation at 2 predict the completed tournament: keeping the five directed edges of the diameter-two example $C_5$, its 32 tournament completions have path counts 9, 11, 13, 15 with multiplicities 10, 5, 10, 7.

There is an exact repair if the marked arcs and the packing coefficients are retained. Given an undirected graph $G$ of girth at least five, independently orient *all* pairs to obtain a uniform tournament $T$. In its packing polynomial keep only directed five-cycles and packings whose edges all belong to the marked set $E(G)$. Let $M_k(G)$ count unordered packings of $k$ undirected pentagons. The expectation of the marked coefficient of $t^k$ is exactly $16^{-k}M_k(G)$: each pentagon has two cyclic orientations of its five edges, and disjoint packings use independent edge sets. Thus these coefficients are an honest reduction from Moore pentagon packing to a refinement of the tournament count. This is **not** a reduction to the unmarked scalar $H(T)$.

This also separates the two Chan–Pak gaps in packing language. Three disjoint odd cycles already force $H\ge27$ by considering their eight subpackings. Below 27 the only relevant coefficients are therefore $a$, the number of cycles, and $b$, the number of disjoint pairs, with $H=1+2a+4b$. For 7 a realizing packing catalogue would have to be $(a,b)=(3,0)$; for 21 the abstract possibilities are $(10,0),(8,1),(6,2),(4,3)$. These are arithmetic possibilities, not realizable tournament catalogues. The two-cycle layer is thus already the first nontrivial layer on *both* sides.

## One pentagon layer certifies saturation

Let $G$ be a connected $d$-regular ($d\ge2$) graph with girth at least five. Each 3-edge path has at most one pentagon completion, since its endpoints have at most one common neighbor. A common neighbor, when present, is outside the path (a triangle would otherwise occur). The bound
$$
c_5\le \frac{nd(d-1)^2}{10}
$$
is an equality if and only if every 3-edge path completes. This is equivalent to diameter two: the endpoints of a 3-edge subpath of a geodesic of length at least three would have no common neighbor; conversely every 3-path has nonadjacent endpoints and so diameter two supplies one. The count is for unoriented unrooted pentagons. Locally the same argument saturates $d(d-1)^2$ directed 3-paths starting at each vertex, or $(d-1)^2$ paths with a fixed oriented middle edge. This is the pentagon version of unique radius-two transport in the [Moore branch boards](../moore57_shared_edge_boards_20261128/README.md).

Write $r=d(d-1)^2/2$, the number of pentagons through a vertex. Through a given edge there are $(d-1)^2$ pentagons (extend at each end then close). Through a given two-edge path there are $d-1$ (extend at one chosen end then close). Nonadjacent vertices in a pentagon determine its unique two-edge path, so their codegree is $d-1$. If $U$ is the vertices-by-pentagons incidence matrix, the complete two-vertex readout is therefore
$$
UU^T=(r-d+1)I+(d-1)(d-2)A+(d-1)J.
$$
It is rank 1 on $C_5$, rank 6 on Petersen (the four $-2$ eigenvectors vanish under $U^T$), and full rank on Hoffman–Singleton and in the conditional degree-57 case. The two nonconstant Gram eigenvalues in the latter are 110880 and 64680. For $d>2$ the Gram matrix even recovers adjacency by its off-diagonal entry sizes. For background on the adjacency spectrum see [Hoffman–Singleton](https://www.mathpuzzle.com/MAA/29-HoffmanSingleton/Venn%20Diagrams/ibmrd0405H.pdf).

## Two cycles: exact compatibility counts, including at degree 57

Fix one pentagon $C$ in a diameter-two Moore graph. A distinct pentagon cannot share four vertices: the induced graph on four vertices of $C$ is a 3-edge path with unique completion. A triple common to two distinct pentagons must be a two-edge path. The only other induced triple type on a pentagon is edge plus isolated vertex, in which case the two missing vertices are uniquely forced by the common neighbors of the isolated vertex and the two edge ends. A shared pair with no other common vertex must be adjacent because otherwise the common neighbor is forced into both cycles.

It follows that the counts $b_i$ of other pentagons meeting $C$ in $i$ vertices satisfy:
- $b_3=5(d-2)$, from the five two-edge subpaths.
- $b_2=5((d-1)^2-1-2(d-2))=5(d-2)^2$, counting shared edges and subtracting the cycles counted along their two triples.
- $b_1=5(r-1)-2b_2-3b_3$, counting point incidences.
- $b_0=c_5-5r+4+5d(d-2)$ by subtraction, hence $M_2=c_5b_0/2$.

| Degree | Pentagons | $b_0$ | $b_1$ | $b_2$ | $b_3$ | Disjoint pairs |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 0 | 0 | 0 | 0 | 0 |
| 3 | 12 | 1 | 0 | 5 | 5 | 6 |
| 7 | 1260 | 809 | 300 | 125 | 25 | 509670 |
| 57, conditional | 58094400 | 57663199 | 415800 | 15125 | 275 | 1674954473992800 |

In particular the Petersen disjointness graph on pentagons is exactly six edges: the six complementary-pentagon pairs from the [Petersen/Kuratowski flow session](../petersen_kuratowski_flow_triangles_20261128/README.md). The unordered undirected packing polynomial here is exactly $1+12t+6t^2$. Hoffman–Singleton lacks the opposite-pentagon uniqueness, and degree 57 would instead require more than 57 million disjoint partners at *each* pentagon. The degree-57 entries are necessary totals, not evidence of existence.

The pair profile does not determine the next conditioned count even in the known case. The replay classified every Hoffman–Singleton pentagon pair by intersection size and then counted third pentagons disjoint from both. For intersection sizes 0, 1, 2, 3 respectively, the possible counts are
`{458,486,500,528}, {532,546}, {602,616}, {672}`.
There are 83763120 unordered triple packings. In particular the disjointness graph on Hoffman–Singleton pentagons is **not** strongly regular: adjacent vertices (disjoint pentagons) have four different common-neighbor counts. A scalar or pair-type reduction to constant degree-57 intersection numbers at this layer would need additional hypotheses.

The common obstruction is compatibility after local counts have been fixed. For Chan–Pak the two absent scalar budgets do not specify which cycles can be disjoint; for Moore, even the full two-cycle intersection row above does not assemble the pentagons on a common vertex set. In particular the familiar 21-dimensional negative eigenspace in Hoffman–Singleton and the $+7$ eigenvalue at degree 57 should not be substituted for an implication about $H=21$ or $H=7$. The marked packing transfer says exactly which arithmetic data survive, and the next construction target is to classify the cross edges of two disjoint pentagons, and find which such configurations can coexist around a common pentagon.

Replay: `node replay.js` exhaustively enumerates the pentagon and pair data for $C_5$, Petersen, and the standard pentagon/pentagram model of Hoffman–Singleton, and the 32 directed-$C_5$ tournament completions.

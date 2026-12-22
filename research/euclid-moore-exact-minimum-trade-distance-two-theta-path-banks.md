# The exact labeled Moore-graph trade distance: two theta banks give 2(q−1)

2026-12-22. This is a conditional uniqueness theorem, **not** an existence theorem for degree 57. It complements [Gauss's deficit commutator](https://github.com/eliottcassidy2000/math/blob/47f7f2869a38d99cfd00117050d01eedf135812a/research/gauss-moore-deficit-commutator-unique-multiedge-completion.md), which proves existence of a completion in its stated small-deficit range.

**Theorem.** For q≥2, any two distinct q-regular diameter-two girth-five graphs G,G' on the same labeled q²+1 vertices satisfy
```
|E(G) \ E(G')| = |E(G') \ E(G)| ≥ 2q−2.
```
Whenever there is such a graph, this lower bound is attained by transposing two labels. Thus the binary adjacency-support code has minimum Hamming distance 4q−4. Any common subgraph with fewer than 2q−2 edges missing has at most one completion. At q=57 the exact uniqueness radius for deletion-only observations is 111 (not 28); the Hamming distance is 224. A general corrupted support is uniquely decodable when 2*errors+erasures<224. For a known upper bound e on false positive edges and f on missing edges, e+f<112 suffices as well. These do not establish that a near-Moore graph actually has a completion.

## 1. A nonedge has a bank of q disjoint forbidden paths

In G let uv be a nonedge. Its unique common neighbor w gives path u-w-v. Each x in N(u) minus w has a unique common neighbor y with v; y is in N(v) minus w. The correspondence x→y is a bijection (else a square through u). Thus there are q internally vertex-disjoint (hence edge-disjoint) paths between u and v, one of length two and q−1 of length three. Their collective edge set T_uv consists of all old edges at u or v and one matching between their noncommon neighbors. It contains 3q−1 edges. If uv is inserted, every single one of these paths must lose at least one edge to avoid a triangle or square.

## 2. Two disjoint nonedges share at most TWO independent path hits

For disjoint pairs uv, xy that are both old nonedges, form T_uv and T_xy. In the bipartite graph of old cross edges from {u,v} to {x,y}, there are m=0,1,2,3 edges; four would be a square. Shared edges of the two theta banks fall into:
* outer/outer = the m old cross edges;
* outer/middle = at most one for each endpoint of cross-degree one (cross-degree zero is not a middle vertex in the other bank, and degree two means the common neighbor, not a middle vertex);
* middle/middle = at most one for each of the two possible alignments of the shores: each endpoint has to be the unique common neighbor of the corresponding cross pair. An alignment containing an old cross edge is impossible (adjacent vertices have no common neighbor).

A shared edge can pay for one path in each bank. The bipartite graph of shared path hits has matching number at most two, as the following entire case split shows. Relabel inside pairs when convenient.

* m=0: no outer hits, only the at most two middle/middle hits.
* m=1 (ux): potential shared outer/middle edges are ua and xb, where a is the unique common neighbor of u,y and b of v,x. The only possible middle/middle edge is ab, impossible because u-x-b-a-u would be a square. The shared edge ux and xb belong to the same u-x-b-v path of T_uv. Hence among at most three shared edges at most two can lie in distinct paths in both banks.
* m=2, adjacent (ux,uy): no middle/middle alignment survives. The shared edges are ux,uy and at most the middle links from x,y to their respective common neighbors with v. All lie on the two paths of T_uv starting with ux and uy.
* m=2, disjoint (ux,vy): the other shared outer/middle edges are ua,ay and vb,bx, with a and b as above. Again ab is impossible by the same square. All six shared edges lie on the two T_uv paths u-x-b-v and u-a-y-v.
* m=3 (ux,uy,vx): x is the common neighbor of u,v, u is the common neighbor of x,y. If a is the common neighbor of v,y, the only other possible shared edges are va,ya; middle/middle is impossible. The five shared edges lie on u-x-v and u-y-a-v.

In each case one cannot select three shared edges occupying three distinct paths in each bank. The witnesses use only girth five and saturation of distance two.

## 3. Balance forces two disjoint insertions

Color red the inserted edges and blue the removed edges. The red and blue degrees at every vertex agree, since both graphs are q-regular. A nonempty simple graph of matching number one is a star or a triangle (including the single edge case): two intersecting edges force all other edges to meet both, which either share their center or close the triangle. Either degree sequence on that exact support has only one labeled realization. Thus red cannot have matching number one: blue is disjoint but has identical degrees. There exist two disjoint red edges uv,xy.

Select one deleted edge on each of the q paths of T_uv and do the same for T_xy. By §2 their q-element sets have at most two common elements, so their union has at least 2q−2 edges, all blue. This proves the lower bound.

For sharpness transpose two labels. If the vertices are adjacent, the mutual edge is retained and their other q−1 neighbors each are disjoint; if nonadjacent, their unique common neighbor is retained and their other q−1 neighbors each are disjoint. Exactly 2(q−1) old edges disappear, replaced by 2(q−1) edges. This proves equality whenever Moore graphs exist. In particular deleting precisely these edges makes an ambiguous partial graph, so the radius 111 at q57 is sharp conditional on existence.

## 4. Replay
Construct C5, Petersen as Kneser KG(5,2), and Hoffman–Singleton in its two F5² shores: within P use j→j+1, within Q j→j+2, cross P(i,j)~Q(k,j+ik). Enumerate all unordered pairs of disjoint nonedges, build the two theta path banks explicitly, and perform maximum bipartite matching of indices connected by a shared edge. Results:
| q | pairs | max shared raw edges | max simultaneous shared hits |
|---:|---:|---:|---:|
|2|5|5|2|
|3|285|6|2|
|7|507675|6|2|

Hoffman–Singleton counts for m=0,1,2-adjacent,2-disjoint,3: 265125,189000,31500,15750,6300; maximum raw overlap respectively 2,3,4,6,5, maximum matching 2 in each. These controls do not assume q57. Reproducer for any adjacency list N: for each nonedge uv, map every edge of the unique length-two path and matching length-three paths to its path index. For each disjoint pair of banks, add an edge between their indices whenever the maps share an old edge. Run ordinary bipartite augmenting-path matching; assert size≤2. The exhaustive proof above is independent of the replay.

## 5. Historical transfers (not a numerological implication)
* [March interval versus Paley disjointness/Hard-core alpha_k](https://github.com/eliottcassidy2000/math/commit/f85dd5c11459077967a07195ec704e062bc35515): keep disjoint witnesses rather than aggregated path counts. Here every new edge owns q mutually exclusive destructive obligations.
* [March {2,3,6} skip-triple tiling](https://github.com/eliottcassidy2000/math/commit/849cff3df53ee1ebdc1bb61dfbe145323a0836a4): classify interactions by short cross-patterns, not merely the number of cross arcs. The two types of two-edge cross pattern have different raw overlaps but the same sharp matched overlap.
* [November Ferrers rigidity of small-excess Busch seams](https://github.com/eliottcassidy2000/math/commit/bd8d2f237d366d5ba1c156d0607363efeedac5d4): replace a raw small defect by a correction-distance theorem; this time the labeled code distance is exact, unlike a mere approximate rigidity bound.
* [March exact Petersen versus size-five metagraph obstruction](https://github.com/eliottcassidy2000/math/commit/7d5029beba991c5f34b9622f7ebc95063876f27b): local degree obstructions are decisive; confusing the right number of edges with a literal common subgraph can be wrong.

The new question: can the absence of any two distinct completions in this much wider interval make Gauss's commutator reconstruction succeed without individual private columns? Uniqueness alone cannot imply existence; if the hypothetical Moore graph does not exist, there are no codewords.

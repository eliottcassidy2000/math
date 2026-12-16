# First-positive covers for linked seam bands

In the [two-copy Petersen incidence model](https://github.com/eliottcassidy2000/math/blob/ab4a37968094d077676a68f89b6ebe6d12bd5657/research/collatz-petersen-three-seam-tetrahedral-read-budget.md) the true support is empty or the endpoints of an edge of H. Read each seam through two distinct physical copies, no copy twice, with at most one wrong answer. Omit isolates. This is detection, not location; it is not the pooled-XOR model.

## Exact adaptive certificate on any graph

Choose an ordered all-zero schedule W with at least two queried incidences on each edge. At index i, change just that answer to one, at vertex v. Then define C_i as the minimum number of additional available copies needed to give every edge containing v three total incidences, and every edge avoiding v one. The adaptive optimum is the minimum over W of max(|W|, max_i(i+C_i)).

Indeed, the null allows the first positive and every later zero. An alternative edge containing v has used no lie at that positive, so takes two queried zero incidences to exclude, in addition to the positive incidence at v. An edge avoiding v has spent its lie there, so only one zero incidence is needed. The optimization computes precisely the necessary extension on these null-feasible transcripts. Conversely, use W until a positive, then follow an optimum extension for that branch. A second positive decides nonzero immediately; zero answers through the extension exclude all nonzero alternatives. The same law holds for any all-zero reference and a finite alternative-support family, replacing edge incidence by the corresponding query support. In the seam model a minimum fixed bank costs n+τ(H), since every seam must be read, and seams read twice must form a vertex cover.

## A closed form for star bands

For G disjoint stars K_{1,d}, d≥2, the fixed optimum is G(d+2) and the adaptive optimum **2G+d**. Read the centers twice in star order. Two zeros discard a band and two positives reject the null. With a mixed pair the lie is spent, so read all d leaves there and one center from each later band. At star i the bill is at most 2i+d+G−i≤2G+d.

For the lower bound call a star dense if the null schedule reads every leaf. Each star costs at least two null queries; a nondense star must query both center copies, and a dense star costs at least d+1 (if no center copy is read, each leaf needs both). Two dense stars therefore cost at least 2G+2(d−1)≥2G+d. With one dense star, a cheaper schedule must have exactly 2G+d−1 null queries, all needed to hit two incidences on every edge: one center plus all leaves in the dense star and just two centers in each other. Flip the last query to one; an edge of incidence two still needs one more query. If no star is dense, flip the last second-center query to one. On the ensuing zero branch one must then read every leaf of that star that remained unread; each of those edges has only one earlier zero incidence. The prefix already pays for all 2G center copies, and the branch now pays for at least d leaf reads.

## Complete multipartite contrast

For a complete multipartite graph on n vertices and at least two nonempty parts, the fixed budget is 2n−p for largest part size p, and the adaptive optimum **n+1** even without fractional perfect matching. The generic upper reads every vertex once, and if a unique positive appears, verifies it with its other copy. For the lower bound if all vertices are read on the null path, only the case of exactly one read each can finish by n; flipping the last query leaves an incident edge viable. If a vertex is omitted, all omitted vertices lie in a single part P, and every vertex outside P must be queried twice. At the last outside second read, flip that answer to one. Every vertex of P not yet read must now be queried on the ensuing zero branch. The total is at least 2(n−|P|)+|P|≥n+1.

These results keep two separately faultable physical copies per seam. They do not assert that a literal multiplication-table cell realizes these pair graphs.

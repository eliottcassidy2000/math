# Erdős #151: two free edges at the quadratic boundary, regardless of endpoints

Call an edge free if it is in no triangle. A set is safe if it contains no ambient maximal clique of size at least two. For any graph with at most two free edges, maximum degree d≥8, and n≥floor(d²/2), **some maximum-degree neighborhood extends by one nonneighbor to a safe set of size d+1**. In particular every graph on 40 vertices of maximum degree nine with at most two free edges has a safe ten-set. This settles the endpoint-independent two-free-edge case, not unrestricted [Erdős #151](https://www.erdosproblems.com/latex/151).

This uses [Littlewood's one-edge link budget](https://github.com/eliottcassidy2000/math/commit/da9a39a1beed0b86eab3d639ba94b022793440b8) and complements [Cauchy's maximum-degree endpoint case](https://github.com/eliottcassidy2000/math/commit/9389f2dbc08bbc909dc396f215852123a43fa64f). The new move is to charge a directed witness to its **receiving link**. Individual receiving links may contain a residual path after deleting isolated edges, but every receiver has at most one chargeable maximum-degree leaf, while every sender forces at least two.

## 1. Reduce to free endpoints strictly below maximum degree

For completeness, if a free edge touches a degree-d vertex v, let S=N(v), U=V\(S∪{v}), u=|U|, and let k≥1 count free edges at v. Their endpoints are isolated in G[S]. The other q=d−k vertices in S have link minimum degree one and send at most q(d−1)−2ceil(q/2) edges to U. At most 2−k vertices of U meet a free edge into S. If no w∈U extends S safely, each other w must see an adjacent pair among the q link vertices. This demands at least 2(u−2+k) edges from those vertices to U. It exceeds the upper bound: for k=1 the difference is at least d−5 when d is even and d−7 when d is odd; for k=2 it only increases. Thus assume no free edge touches any degree-d vertex.

## 2. Uniform link budget and shapes

Suppose no degree-d neighborhood extends safely. For any such v define S,U,u as above, F=G[S], e=|E(F)|, and let b be the number of exterior vertices (in U) with a free edge into S. Call those vertices exceptional. Since v lies in no free edge, F has minimum degree at least one. Every ordinary exterior vertex w sees an edge of F. Otherwise S∪{w} contains no triangle through w, and no edge through w is free, so cannot contain a maximal clique through w; cliques in S extend by v.

Let D=Σ_{a∈S}(d−deg_G(a)) and let E be the sum of d_S(w)−2 over ordinary w and d_S(w) over exceptional w. A free endpoint in S is below degree d, so b>0 implies D≥1 and E≥b. Counting edges between S and U gives
```
D + E + 2(e−ceil(d/2)) ≤ 2+2b,           0≤b≤2.
```
Thus e≤ceil(d/2)+1. Call the link *crowded* if equality holds in this last bound; then D+E≤2b and in particular D≤2, E≤4. For b=0 both are zero.

An isolated three-vertex path in F is impossible whenever D+E<d−1. In fact, its leaves send at least 2(d−2)−D incidences to U, while the center sends at most d−3. The difference is at most E: an ordinary exterior vertex that meets the center can charge any positive leaf-minus-center count to d_S(w)−2; if it misses the center, its required link edge avoids the two leaves. At exceptional vertices the whole incidence is charged. In a crowded link D+E≤4. In an uncrowded odd-d link D+E≤6<d−1 as d≥9, but minimum degree one with precisely one unit of degree excess would force such a path. So uncrowded links exist only at even d and are matchings.

Remove all isolated edges from a crowded F; call the remainder R. For even d, the total degree excess Σ(deg_F−1) equals two. No cyclic component fits, and no P3 fits by the preceding bound, so R is a tree on four vertices. For odd d, the excess is three, so R is a triangle or a tree on five vertices: any cyclic component costs at least its number of vertices, and any remaining tree component costs size minus two and cannot be a P3. No clique-number restriction is imposed.

## 3. Each receiver has at most one high leaf

A high leaf of F is a vertex of full ambient degree d that is a leaf of F with a nonleaf neighbor c. Such a leaf needs at least one outside neighbor not adjacent to c, since its exterior degree is d−2 and the exterior degree of c is at most d−3. For each high leaf pick one such exterior witness. A given ordinary witness has an edge in its S-neighborhood, and neither endpoint of that edge can be a high leaf assigned to it (the assigned leaf's unique link neighbor is absent). Thus it carries at most d_S(w)−2 assignments. For an exceptional witness, choose an incident free endpoint inside S, which has degree below d and cannot be an assigned high leaf. It carries at most d_S(w)−1 assignments. Altogether there are at most E−b high leaves. A matching has none. In a crowded link, E−b=0 if b=0; if b>0 then D≥1 and E≤2b−1, so E−b≤b−1≤1. This is the receiver bound.

## 4. Every sender forces at least two distinct receivers

An exterior vertex is thin if it is ordinary with exactly two neighbors in S; there are at least u−E. Its two neighbors form a link edge. If this is an isolated link edge ac and a has ambient degree d, draw the arrow v→a. In F_a=G[N(a)], v is a leaf whose unique neighbor is c, because a and v have just one common neighbor. The thin witness lies in F_a and is adjacent to c but not v, so c is nonleaf. Consequently each distinct incoming arrow makes a distinct high leaf in F_a, and indegree is at most one.

We show that each v has outdegree at least two.

* **Uncrowded (even d).** All thin vertices use isolated edges. If at most one high endpoint occurs among the used edges, then all used edges lie in at most D+1≤5 vertices, so at most two edges are used. Each has a low endpoint and can carry at most d−3 thin vertices, by its exterior degree. But u−E≥d²/2−d−7>2(d−3) at every even d≥8.
* **Crowded.** Thin vertices touching R use two of its exterior incidences; their number is at most [|R|(d−1)−2|E(R)|]/2. For the even four-vertex tree this is 2d−5, and for the odd triangle or five-vertex tree it is at most (5d−13)/2. Therefore the number using isolated edges is at least d²/2−3d for even d or (d²−7d+2)/2 for odd d. These lower bounds exceed d−3 for d≥8 even or d≥9 odd. If there were at most one high endpoint among the used isolated edges, then with D≤2 at most one edge could be used: two disjoint used edges with at most one high endpoint require at least three low endpoints. One edge with a low endpoint cannot carry more than d−3 thin vertices.

The directed witness graph is on the nonempty finite set of maximum-degree vertices. Its total outdegree is at least twice the vertex count, and its total indegree is at most the vertex count. Contradiction.

The proof is a local incidence and global pigeonhole argument, with no enumeration assumption. Degrees six and seven when both free edges miss all degree-maximal vertices are not claimed, and neither is the general conjecture.

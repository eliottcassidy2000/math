# Erdős #151: a neighborhood extension at the quadratic boundary

Call a set safe if it contains no maximal clique of the ambient graph of size at least two. Write d=Δ(G). **If every edge belongs to a triangle, d≥6, and |V(G)|≥floor(d²/2), then some open neighborhood of size d can be extended by one nonneighbor to a safe set.** In fact that nonneighbor has no adjacent pair in its intersection with the neighborhood. This holds without a clique-number restriction or a two-color edge selector.

At n=40 and d=9 this proves the Erdős–Gallai bound for triangle-supported graphs, including those with K₄: H(40)≤H(39)+1=10. It says nothing about unrestricted order 40 or about all graphs on the next Ramsey plateau. See the [exact problem](https://www.erdosproblems.com/latex/151) and the [earlier order-36 neighborhood argument](https://github.com/eliottcassidy2000/each-problem/blob/main/erdos-151/order-36-disjoint-clique-seams.md) (a single-common-neighbor count is enough there). The [K₄-free tenth plateau](https://github.com/eliottcassidy2000/math/blob/d750fcb3044a20457053d59f2af6d2535eceab02/05-knowledge/results/littlewood_erdos151_k4free_tenth_plateau_page_parity_20261212.md) is a different, broader conclusion within K₄-free graphs. The present lemma can cross the K₄ boundary but needs triangle support.

## The local budget

Suppose that for every degree-d vertex v and every nonneighbor w outside its closed neighborhood, the set N(v)∩N(w) contains an adjacent pair. Let S=N(v) and let F=G[S], with e edges. Every vertex of F has a neighbor in F because the edge to v belongs to a triangle. Let U=V(G)∖(S∪{v}). Write
```
D = sum_{x in S} (d−deg_G(x)),
E = sum_{w in U} (|N(w)∩S|−2).
```
Both are nonnegative. Counting the cross edges from both sides gives 2|U|+E=d(d−1)−2e−D. Since |V(G)|≥floor(d²/2) and e≥ceil(d/2), we get
```
D + E + 2(e−ceil(d/2)) ≤ 2.
```

Two observations apply whenever E=0. Each outside vertex attaches to exactly one edge of F. If x is a leaf in F then x sends at least d−2−D outside incidences, whereas its neighbor y sends at most d−3 if y is not a leaf. When D=0 this forces all leaves to occur in isolated edges. More generally, after removing such isolated edges and writing t for the number of remaining vertices, all remaining vertices have minimum degree two, so e≥(d+t)/2.

## Odd maximum degree

Here d≥7. If e=(d+1)/2, F is a three-vertex path together with isolated edges: by minimum degree one, the degree sum has exactly one unit of surplus. The two leaves of that path send at least 2(d−2)−D total outside incidences. An outside vertex with precisely two neighbors in S can contribute at most one of those incidences and only when it meets the path center. Each outside vertex with more than two neighbors can raise that count beyond its center incidence by at most twice its contribution to E. The center sends at most d−3 outside incidences. Thus
```
2(d−2)−D ≤ d−3+2E ≤ d−3+4−2D,
```
which is impossible for d≥7.

The only alternative is e=(d+3)/2 and D=E=0. Then the leaves form isolated edges, and t≤3. Since d is odd and t cannot be 1, the remainder is exactly K₃. This applies to every degree-d vertex, and all of its neighbors have degree d. Take w outside the closed neighborhood of v and its adjacent pair x,y in S. In the link of x, the vertices v,y,w form an induced three-vertex path: y is adjacent to both, whereas v and w are nonadjacent. This contradicts the just-derived form of every degree-d link as a disjoint union of cliques.

## Even maximum degree

If e=d/2+1, the budget again gives D=E=0, so leaves form isolated edges. The remainder has t≤2 and minimum degree two, impossible (t=0 would give e=d/2). Thus every degree-d link is a matching. In the link F of v, at most D≤2 vertices have degree below d in G. For any w with exactly two neighbors x,y in S, those neighbors form an edge of the matching. Neither x nor y can have degree d in G: the corresponding link would again contain the induced three-vertex path through v and w. So every such w must use the same possible matching edge with two low-degree ends. There are at most d−3 such exterior neighbors, from either low-degree end's budget. But there are at least |U|−E≥d²/2−d−3>d−3 for d≥6. Contradiction.

## From the local pair to a safe set

Choose the degree-d vertex v and nonneighbor w with no adjacent pair in their common neighborhood. Any clique inside N(v) extends by v. Any clique meeting w inside N(v)∪{w} has size at most two, and a size-two clique is supported by a triangle in the ambient graph. Therefore N(v)∪{w} is safe.

**Boundary on using the argument.** Triangle support is used twice and cannot just be dropped: at the link's minimum-degree bound, and when excluding ambient maximal edges through w. The next test is to charge unsupported edges explicitly rather than assume that every exterior obstruction is a pair.

The transfer from the [book-page budget](https://github.com/eliottcassidy2000/abstract-structures/commit/9e93be29fdb9d61752e0bdb15e2d6d1eb448d56c) is to retain the two marked sides of the incidence count, rather than just total triangle mass. The saturated local shapes interact by an induced-path obstruction; unlike a scalar edge count, they cannot be chosen independently.

## Variant with free edges away from maximum-degree vertices

Let f be the number of edges in no triangle. If **no such edge touches a degree-d vertex** and n≥floor(d²/2)+f, the same conclusion holds. Every degree-d link still has minimum degree one. For a fixed v, call an outside vertex exceptional if it meets S=N(v) by a free edge; their count b is at most f. Under the contrary hypothesis every other outside vertex has an adjacent pair in S. Now define E by charging |N(w)∩S|−2 on ordinary outside vertices and the entire |N(w)∩S| on exceptional ones. Cross counting reads 2(|U|−b)+E=d(d−1)−2e−D, so D+E+2(e−ceil(d/2))≤2 just as before. In the odd path case the exceptional vertices' total leaf contribution is bounded by their charge in E; in the even matching case at most E outside vertices are exceptional or have more than two neighbors in S. When E=0 no exceptional vertices exist. Both proofs therefore go through unchanged. The successful neighborhood enlargement uses neither an unsupported edge nor a triangle through its new vertex. This variant does not cover free edges touching maximum-degree vertices.

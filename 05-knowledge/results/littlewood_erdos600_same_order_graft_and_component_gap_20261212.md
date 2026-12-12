# A same-order neighborhood graft for Erdős #600

December 12, 2026. In [Erdős #600](https://www.erdosproblems.com/600), write F_r(n) for the extremal number of edges in a triangle-covered graph with every edge in at most r triangles. Its adjacent gap G_r(n)=F_(r+1)(n)−F_r(n) is asked to diverge. The [one-vertex cloning bridge](https://github.com/eliottcassidy2000/math/commit/757978840b2611ac734f7261fbebd312665af70b) increases order by one; this note gives a legal gain at the same order when neighborhoods can be joined without too many interactions.

## Clean recipient lemma

Let G be triangle-covered with books ≤r. Take nonadjacent distinct vertices u,v and define
```
X = {w∈N(u): dist_G(w,v)≤2}.
```
In the link graph G[N(u)], every vertex has a neighbor (the edge uw is supported) and maximum degree is at most r (its degree there is exactly the book of uw). Remove X, then remove vertices left isolated. Every such isolated vertex had a neighbor in X, so at most r|X| extra vertices are lost. The remaining set W therefore has |W|≥d(u)−(r+1)|X|, has no isolated vertex in its link graph, and is anticomplete to and disjoint from N(v).

Add all edges from v to W, without deleting anything. Old edges not incident with v gain at most one page, the page with third vertex v. The old v-edges keep their old books since W has no edges to N(v). Each new vw is supported by a neighbor of w in W, and has at most r pages because its book is its degree in G[W]. Thus the graph is admissible at cap r+1 and gains |W| edges on the same n vertices. In any cap-r extremizer this proves
```
G_r(n) ≥ d(u)−(r+1)|N(u)∩B_2(v)|.
```
It can be read as a necessary structure of any putative bounded-gap subsequence: high-degree links are quantitatively hit by the two-balls of every nonneighbor.

## Connectedness and many donated components

The argument accepts any number of mutually anticomplete donor links. If G has components C_i, choose one recipient v in component C_k and in every other component a maximum-degree u_i. Graft all N(u_i) onto v. Different donors and the old N(v) have no edges across them, so the preceding verification is unchanged. The gain is Σ_(i≠k)Δ(C_i); choose k minimizing Δ. In particular any disconnected cap-r extremizer gives G_r(n)≥Δ(G)≥2F_r(n)/n (choose a different component as recipient). More generally, if a maximum-degree vertex u is at distance at least four from some vertex v, its whole link can be grafted. At the scale supplied by the [triangle-covered Behrend lower bound](https://github.com/eliottcassidy2000/math/commit/757978840b2611ac734f7261fbebd312665af70b), this diverges along such extremal orders.

These tests do not settle #600: a connected extremizer of small diameter can block the entire clean-link argument. The next usable test is whether an extremal graph must have a positive-size **salvageable** part of some link after allowing sparse cross-interactions, rather than insisting on a completely clean two-ball complement.

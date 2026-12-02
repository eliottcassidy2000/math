# Crossing bounds for a degree-57 Moore graph

The result is conditional only on the existence of the graph, not on a particular tournament encoding. For the usual topological crossing number,
\[
135702530\le {\rm cr}(G_{57}) \le 535228023.
\]
The weaker lower bound 109633943 uses only Pan–Richter's cr(K12)=150 instead of the full Harary–Hill formula. The inputs are [Hoffman–Singleton](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf), [Balko's independent exposition of the Harary–Hill proof](https://arxiv.org/abs/2610.34444) and [Pan–Richter](https://doi.org/10.1002/jgt.20249).

## Lower bound: route a complete graph on the same vertices

For odd degree d, put n=d²+1. Every unordered pair of vertices has exactly one route of length at most two. In a crossing-minimal drawing of the Moore graph, thicken each edge into a bundle of 2d−1 lanes: its own route and d−1 continuations at each end. Use small discs at vertices and small boxes at crossings. Parallel lanes are disjoint outside the vertex discs and crossing boxes.

A crossing of two host edges lifts into at most (2d−1)² lane crossings. We count all of them, including crossings between routes sharing a complete-graph endpoint.

At degree 7 the same estimates give 319 ≤ cr(G) ≤ 1698. At a vertex, put the d groups of ports in small intervals around equally spaced positions on the disc boundary; the actual order of lanes within groups can be arbitrary. Join a route passing through by a chord, and a route ending there by a straight radial segment. There is one chord per pair of groups, and d radial segments ending at the center from each group. Generic choices avoid triple intersections away from vertices. Chord–chord crossings with four different groups contribute exactly C(d,4); other pairs contribute at most d C(d−1,2). For a chord between two groups and a radial segment from a distinct group, the radial segment crosses exactly when its group's direction lies strictly in the minor arc of the two chord groups, by shrinking the port intervals. With h=(d−1)/2 there are d pairs of groups at each cyclic distance 1 through h, hence d h(h−1)/2 eligible group triples, each with d rays. The two endpoint groups of each chord contribute at most 2d more ray crossings. Rays do not cross each other away from the vertex. Thus the full toll per vertex is at most
\[
L(d)=\binom d4+d\binom{d-1}2+d\left(\frac{d h(h-1)}2+2\binom d2\right).
\]
Consequently \({\rm cr}(K_n)\le(2d-1)^2{\rm cr}(G)+nL(d)\). There is no issue with self-intersections of routes: a length-two route uses incident edges that do not cross in the original minimum drawing. The calculation does not require the complete-graph drawing to be simple.

## Upper bound: thin an optimal drawing

Randomly relabel a crossing-minimal drawing of K_n and retain the Moore edges. The chance that the two edges at any crossing survive is \((\binom m2-n\binom d2)/(3\binom n4)\), where m=nd/2; a minimum drawing has only independent crossings. Taking the floor of the expectation gives the upper bound.

## A rotation-system test from genus

Any cellular orientable embedding has face boundary lengths at least five (a boundary walk has no immediate reversal, since all degrees exceed one). If the surface has genus g, its total face-length excess is
\[
\sum_f(\ell(f)-5)=10g-3m+5n-10.
\]
At degree 57 this forces \(g\ge26164\). At equality there is only **five** units of excess, so all but at most five faces are pentagons. A graph encoded by branch matchings would need a *single consistent cyclic order* of the 57 incident edges at every vertex for such a near-pentagonal embedding. Excluding every such rotation system would only exclude minimum orientable genus, not the abstract Moore graph. The same Euler lower genus gives 1 for Petersen, 29 for Hoffman–Singleton. For degree 2 the graph is the planar 5-cycle.

## A possible refinement, not used in the bounds

For independent host edges, at most one adjacency can run across their four endpoints (two would make a triangle or a square). With none, the four cross endpoint pairs have distinct common neighbors, inducing four pairs of lanes whose complete-graph endpoints are not disjoint. With one, say u–x, vertex u is an endpoint of d routes on e and one on f; x gives another d duplicated-endpoint crossings, and the common neighbor of v,y gives one more. These 2d+1 overlaps are distinct because no length-two route uses both host edges. Therefore a bound for **independent** complete-graph crossings in these particular routed drawings would unlock a refined weighted inequality. We do not subtract these overlaps from the ordinary crossing budget.

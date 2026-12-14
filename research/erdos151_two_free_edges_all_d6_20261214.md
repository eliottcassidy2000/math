# Erdős #151: the two-free-edge neighborhood bound for every d≥6

Call an edge free when it lies in no triangle. A set is safe when it contains no ambient maximal clique of size at least two. **If G has at most two free edges, maximum degree d≥6 and n≥floor(d²/2), some open degree-d neighborhood extends by one vertex to a safe set.** This completes the restricted two-edge result of [Weil for d≥8](https://github.com/eliottcassidy2000/math/commit/a511ca198716e137223b9290c311b2ac201cff05), with no assumption on where the two edges lie. It does not establish [unrestricted Erdős #151](https://www.erdosproblems.com/latex/151).

If either free edge touches a maximum-degree vertex, use the [marked endpoint result](https://github.com/eliottcassidy2000/math/commit/9389f2dbc08bbc909dc396f215852123a43fa64f), including its degree-seven equality case. It remains to handle d=6 and d=7 when both free edges miss every degree-d vertex. Assume no degree-d neighborhood extends. Use Weil's notation: for a degree-d v, S=N(v), U=V(G) minus (S union {v}), F=G[S], Δ the sum of degree deficiencies in S, and E the exterior incidence surplus (charge k_w−2 for ordinary w and k_w for exceptional w, where k_w is the number of its S-neighbors; exceptional means it has a free edge to S). As in that proof, ordinary w sees a link edge, and
```
Δ + E + 2(|E(F)|−ceil(d/2)) ≤ 2+2b ≤ 6,
```
where b≤2 counts exceptional vertices. The structural arguments for nonminimal link edge count use only this budget and the marked leaves, not d≥8. The possible links are clique unions or the marked P₄/P₅ shapes, with the extra possibility of a P₃ and two isolated edges at d=7 and minimal link edge count.

## The extra P₃ at degree seven forces twins

Let x,y be the leaves of the link P₃ and c its center. Their exterior incidence difference is exactly
```
cross({x,y})−cross({c}) = 6−δ_x−δ_y+δ_c.
```
Weil's leaf bound says this difference is at most E. The budget says Δ+E≤6. Thus equality holds throughout: every deficiency is on x or y, and every exterior vertex realizes equality in its own contribution to the leaf bound. In particular c and the endpoints of the other two link edges have degree seven.

An exceptional vertex can see only leaves x,y: to realize its charged k_w as the difference, each neighbor must contribute +1. An ordinary vertex that sees c can see only c and leaves, since equality in l_w−1≤k_w−2 excludes any other neighbor. An ordinary vertex that misses c must see exactly two non-leaf vertices forming one of the isolated link edges and may additionally see either leaf. This follows because its witness link edge cannot involve the leaves without c, and equality says k_w−l_w=2.

Take an isolated link edge ac' (rename its endpoints if desired; neither is the P₃ center c). Its two degree-seven endpoints have identical closed neighborhoods: each has the other endpoint, v and the same five ordinary exterior vertices W. Any w in W sees no other link edge within its S-neighbors, even if it sees a leaf. If two vertices w,w' in W were adjacent, the triangle formed by w and the two endpoints would not be maximal in G; no edge from w to S is free, and all cliques entirely in S extend by v. Then S union {w} would be safe, contrary to assumption. Hence W is independent. The link at either twin endpoint is a star centered at the other. A vertex outside its closed neighborhood is nonadjacent to the other twin and, unless it sends a free edge into the link, therefore extends that neighborhood safely. There are at least 16 such outside vertices and at most two exceptions. This excludes every P₃ exceptional link.

## The remaining incidence contradictions at d=6,7

For the marked P₄ or P₅ link, Weil's endpoint argument applies verbatim: Δ≤2, E≤4, and at most one maximum-degree vertex adjacent to v can itself have an irregular link. A clean exterior vertex (ordinary and with exactly two S-neighbors) can only use deficient or irregular sites, because a maximum-degree endpoint of its link edge has an induced P₃ in its own link. The number of clean vertices is at least |U|−E, while at most three eligible sites of exterior capacity d−2 yield at most 3(d−2)/2. At d=6 the lower bound is 11−4=7>6, and at d=7 it is 16−4=12>7.5. Hence no irregular link remains.

All maximum-degree links are now clique unions. Every clean exterior vertex uses two degree-deficient sites, so there are at most Δ(d−2)/2 such vertices. Keep the *joint* budget instead of independently maximizing the two losses: E≤6−Δ and Δ≤4 (because E≥b and b≤2). At d=6 the lower bound is 11−(6−Δ)=5+Δ>2Δ for Δ≤4. At d=7 it is 16−(6−Δ)=10+Δ>(5/2)Δ for Δ≤4. Both contradict the capacity. This completes all d≥6.

The transfer from the [book-page budget atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/book-page-budgets-to-clique-transversals.md) is that deficit and surplus share one budget; treating their maxima as simultaneous loses the degree-six case. At the odd exceptional boundary it is the locus of equalities, not their sum, that identifies the second center. The three-free-edge problem is not addressed here.

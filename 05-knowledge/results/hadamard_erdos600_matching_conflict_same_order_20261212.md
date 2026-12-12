# Erdős #600: pack eligible nonedges at the same order

Let G be triangle-supported with book cap b≥1, and let L(G) be the graph of its nonedges with old codegree between 1 and b+1 inclusive. A single edge of L may be added at cap b+1, as in the [original problem discussion](https://www.erdosproblems.com/forum/thread/600). The following gives a simultaneous augmentation and an inverse condition on any bounded-gap extremizer.

**Theorem.** For any matching M in L, a set of its pairs can be added at cap b+1 iff it is independent in an explicit conflict graph C(M), of maximum degree at most b+1. Hence one can add at least ceil(|M|/(b+2)) edges without changing order or deleting an edge. For b=1, C(M) is a disjoint union of paths and cycles and the optimum among M is given exactly by their independent-set numbers.

## The only possible interaction

Two distinct candidate matching edges xy and uv cannot be in one triangle. Each new edge therefore retains its old codegree, between 1 and b+1. An old edge zw can receive at most two extra pages, one from the new edge meeting z and one from the new edge meeting w. Thus overload occurs exactly when the old edge zw is saturated at b and *both* extra pages are present.

Equivalently xy conflicts with uv iff some x'∈{x,y}, u'∈{u,v} are joined by a saturated old edge, x' is an old common neighbor of u,v, and u' is an old common neighbor of x,y. This is a pairwise condition with no hidden higher-order terms. Charge every conflict of xy to an endpoint u' of the other pair that is a common neighbor of x,y. Each common neighbor can belong to at most one other pair, so deg_C(xy)≤codeg_G(x,y)≤b+1. Greedy coloring proves the bound. If b=1, each path with t vertices contributes ceil(t/2), each cycle floor(t/2).

**Odd conflicts are real.** On vertices 0..5 use the old edges 03,04,05,12,13,15,24,25,34. The edges 05,13,24 have no old triangle; add three distinct private vertices joined to the respective edge's endpoints to give each one page. All the other edges already have exactly one page. The matching (01,23,45) has two pages per candidate and its conflict graph is a triangle: the doubly charged old edges are respectively 13,24,05. Thus the factor one-third for a fixed proposed matching at cap one cannot be improved, and unmatched universal parity arguments would miss the loss.

## What a bounded-gap order would have to look like

Let M_b(n) denote the maximum edge count at cap b and write Δ=M_(b+1)(n)−M_b(n). For **every** extremal input G at cap b, ν(L(G))≤(b+2)Δ. Take the endpoints of a maximal matching: at most 2(b+2)Δ vertices meet every eligible nonedge. Consequently if the additive limit fails, along an infinite sequence of orders every extremizer admits a bounded exceptional vertex set, outside of which each **original** nonedge has codegree either 0 or at least b+2. The counts still refer to G, not the induced deletion.

This is sufficient to rule out bounded gaps on any class of extremizers for which the eligible-chord matching number goes to infinity. It is a same-order reduction; no assertion is made that all extremizers satisfy that structural conclusion. Finite audit: 511 candidate matchings over all supported graphs on 3–5 vertices checked both the exact simultaneous-legality criterion and the claimed degree bound. The 9-vertex construction above separately checks the first odd conflict.

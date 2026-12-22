# Erdős #151: the degree-nine 3/5-page core closes

2026-12-22. Complement to the [analytic degree-eight endpoint tariff](https://github.com/eliottcassidy2000/math/blob/45f4fc4b176dff9c89febc79bb45721dc821b8b0/research/erdos151-degree-eight-analytic-endpoint-page-tariff.md) and Hardy's contemporaneous 3/5-page Hall calculation. **Every K4-free graph of maximum degree nine whose residual core after peeling universally extensible vertices contains no four-page edge has a two-coloring of its edges with no monochromatic triangle.** In particular this closes the entire 3/5-page frozen core, not the full degree-nine case. The condition refers to the post-peeling graph; actual page counts can change during peeling.

## Local lemma

Peel a vertex whenever its link can be made bipartite with at most one edge deletion. The standard extension proof allows reintroducing the vertex after the rest is colored. Every residual link is triangle-free, has ≤9 vertices, and needs ≥2 edge deletions to become bipartite.

Any link vertex of degree ≥6 has an independent neighborhood leaving at most two nonneighbors besides itself; deleting at most one edge between those nonneighbors makes the link bipartite. So the maximum page count is five. Two adjacent degree-five neighbors, or adjacent degree-five and degree-four neighbors, would have disjoint independent neighborhoods of total size at least nine, impossible unless they partition the link and it is bipartite.

Fix a degree-five vertex u in a residual link L. Its five-element independent neighborhood A leaves exactly three other vertices B besides u. If B spans at most one edge, the usual A vs {u}∪B partition succeeds after at most one deletion. Thus B induces a path x−y−z. Moving y into the A shore shows that y has at least two neighbors in A, else at most one edge remains internal. Any such neighbor cannot see x or z and is of degree exactly two. Any heavy neighbor in A (degree ≥3) sees both x and z, since these are the only independent pair in B. There can be at most three heavy neighbors in A.

Now the crucial additional exit: **three heavy neighbors force BOTH x and z to have degree four**. They are adjacent to y and all three heavy neighbors, and the two remaining vertices of A are the degree-two neighbors of y and cannot see x or z. No other possible edges exist. Hence in a core without any four-page edge every degree-five link vertex has at most TWO heavy neighbors.

For a five-page edge e, count its literal pages L_e (two other heavy edges) and leaf pages R_e (one other heavy edge). From the two endpoints, the total number of heavy partners satisfies

    2 L_e + R_e ≤ 4.

This improves the generic degree-nine estimate ≤6 exactly on the no-four-page branch.

## Hall budget with strict slack at every five-page variable

After exact light-tree elimination, use the following physical-page capacities. A three-page edge is charged 1/3 at each occurrence. A five-page edge is charged 1/3 at a literal page, 1/6 at a leaf page, and zero at a page having two light partners. Then its entire column budget is at most

    L_e/3 + R_e/6 ≤ 2/3.

Each literal clause has charge one. A long light-dual tree has at least two leaves; each leaf has two heavy edges and one light. No two five-page edges can coexist in a triangle, so at least one leaf name is three-page, and its total charge is ≥1/3+1/6=1/2. Thus each long clause receives at least one unit. If it contains no five-page name, its two leaves give at least 4/3 instead. The same raw-occurrence normalization as in the degree-eight theorem gives a Hall matching of distinct heavy names, even if some occurrences have zero tariff (all incidences remain available to the matching, and weights need only supply Hall).

In a tight clause family every incident variable must have column weight one. Hence none can be five-page, since its column weight is ≤2/3 even before normalization. If a long clause uses only three-page names it discounts every occurrence, so it cannot be tight either. Every tight family is literal cubic and isolated, with three physical pages per edge. Apply the previously proved [three-page physical selector theorem](https://github.com/eliottcassidy2000/math/blob/96c90237a604ebd875d9570f9c980a1c19e62928/research/shannon-erdos151-all-three-page-graphs-heawood-fragment-exclusion.md). Remove these isolated families, and strict Hall solves all remaining signed NAE clauses by the free-variable directed forest. Recover the eliminated lights and reinsert the peeled vertices. Recolor zero-page edges red and apply the independent-set comparison to get the #151 bound.

This extends Hardy's leaf-budget argument: the previously unresolved tight mixed paths cannot exist at all without four-page edges. The four-page branch remains open. In particular the local claim is NOT that arbitrary degree-nine links allow no five-page edges; rather, maximal three-heavy-neighbor incidence for a five-page edge necessarily generates four-page witnesses in that same link. This supplies a concrete next coupling test between the 4- and 5-page shores.

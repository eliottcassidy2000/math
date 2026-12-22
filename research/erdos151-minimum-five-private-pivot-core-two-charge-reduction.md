# Erdős #151: minimum-five private-pivot cores are reducible at degree nine by a two-charge Hall orientation

2026-12-22. Extend Riemann's all-size private chord cycle-square reduction, Parmenides's one-sided agreement, Hardy's exact partition charge SAT, and Littlewood's minimum-internal-degree-seven private-pivot removal. The point is a new physical deficit count; the exposed graph may have maximum degree FIVE, yet a two-charge orientation always exists. No classification of its cycles or global frozen-link SAT is needed.

**Theorem.** Let G be a K4-free graph with maximum degree <=9. Let S induce a core K=G[S] with minimum internal degree >=5. Suppose every triangle of K has a designated globally private edge (lies on just that triangle of G), every internal edge has at most TWO exterior pages (common neighbors outside S), and each internal edge with two exterior pages lies on at least two internal triangles. Then any legal red/blue coloring of G-S extends to G. The exterior-page hypothesis automatically holds for an exposed internal edge with >=2 internal pages and total page cap four. No bound on the internal page count of unexposed edges is needed. In particular such a core cannot appear in a minimal degree-nine selector counterexample. If the minimum internal degree is >=6, the result holds without needing an exterior-page cap: charge all receiver groups at all vertices.

We use the original physical graph and retain the actual neighbor identities, not a projected interaction graph.

## 1. Two elementary outside-link colorings

At core vertex v, let L_v be the frozen-colored triangle-free link induced by the outside neighbors of v. We need bits on the spokes from v to these outside vertices, so each frozen edge of color c forbids both its endpoints receiving c.

**At most three outside vertices:** every group of outside sites that is independent in L_v can be made monochromatic, simultaneously for ALL such groups. If L_v has only one frozen edge color (or no edges), give all sites the opposite color. Otherwise a mixed-color triangle-free graph on <=3 vertices necessarily is a two-edge path. Its only nontrivial independent group is the two leaves. Color by its ordinary bipartition; every edge has opposite endpoints and every independent group is uniform. This proves the page-unrestricted minimum-degree-six claim.

**At most four outside vertices:** any TWO prescribed independent PAIRS can be made monochromatic (their colors need not agree with one another). If two pairs are disjoint, give one each color. If distinct and overlapping, their union has three sites, with at most the single edge between the two noncommon sites. Give the three the color opposite that edge (arbitrary if absent); put the fourth site, if any, in the opposite color. This handles all edges. If the pairs coincide or there is only one, give that pair one color and the remaining sites the opposite. Choose the latter color not equal to the frozen color of their possible joining edge. If no equality is requested, L_v is triangle-free on at most four sites, hence bipartite; use a bipartition. This elementary proof permits overlap and all frozen signs. No five-site classification is needed.

## 2. Exposed double groups and the degree-five residual

Only internal edges with two outside receivers require a charge; a single receiver can never give two contradictory demands. Call the graph of those double-receiver edges D (its vertices are core vertices). A double group is an independent pair in each endpoint's outside link: adjacent receivers together with the internal edge would make K4.

Assign every D edge incident to a core vertex of internal degree >=6 to one such endpoint (arbitrarily if both qualify). These endpoints can accept all charges by the first lemma: at most three exterior neighbors. What remains is precisely the subgraph D5 of D induced on internal-degree-five vertices. Each such vertex has at most four outside neighbors. We will orient the edges of D5 so each vertex owns at most two, and use the second lemma there.

**Physical deficit lemma.** Whenever v has degree five in D5, each of its five D5-neighbors has degree <=3 in D5.

Proof. Every one of v's five internal edges is then double-receiver and connects to another internal-degree-five vertex. None is globally private, since each has two exterior pages. For any neighbor u, if uv lies on at least two internal triangles uvw and uvw', then in each triangle both edges at v are double-receiver, so the designated globally private edge is necessarily uw or uw', respectively. This gives two DISTINCT incident edges of u that cannot belong to D5. Hence d_D5(u)<=5−2=3.

This is where the hypothesis of at least two internal pages on double-receiver edges is used. In the usual page-four setting it is supplied by the existing exposed-edge assumption.

## 3. Hall orientation, all degrees and all core sizes

For every vertex subset X of D5, let n5 be the number of vertices of induced degree five, and n_low the number of induced degree at most three. Every induced-degree-five vertex has all five of its neighbors in X, and each has induced degree at most three by the deficit lemma. Counting these incidences,

    5 n5 <= 3 n_low.

Thus

    sum_{v in X} d_{D5[X]}(v) <= 4|X| + n5 - n_low <= 4|X|.

Equivalently |E(D5[X])|<=2|X| for every X. Now form the bipartite matching problem with one demand for each edge of D5, and two available slots at each vertex, each demand adjacent to the two slots at each endpoint. For any set of edge demands F, all edges lie in the induced graph on their incident vertex set X; its size is <=2|X|, precisely the number of slots available to F. Hall gives a matching, i.e. an orientation assigning each edge to one endpoint, with no vertex owning more than two. Algorithmically one ordinary capacitated matching, not an exponential local charge SAT.

This bound tolerates vertices of degree five and even dense portions: their actual private pivots pay the two missing neighbors at every adjacent vertex. It is an endpoint physical charge, not a maximum-degree-four orientation assumption.

## 4. Reconstruct the full edge coloring

For each core vertex independently, use its designated owned equality groups and the appropriate outside-link lemma. Then all triangles involving exactly one core vertex and two outside vertices are already legal. Each remaining internal edge receives a demand from an outside page only when its two spokes have the same bit; that demand is to give the internal edge the other color. Whenever there are two outside pages, their two potentially conflicting demands agree because the charged endpoint gave its two spokes equal bits. Under min-degree-six unrestricted-page variant, at least one endpoint, in fact both, has uniformly colored receiver groups of every size, so arbitrarily many demands still agree. Therefore give each retained internal edge a color meeting all its exterior demands; choose arbitrarily if it has none.

The designated globally private edge of each internal triangle has no exterior page and belongs to no other internal triangle. Color that edge last to make its triangle nonmonochromatic. Distinct triangles' designated edges are distinct and cannot have been used in another triangle's constraints. This creates a full legal coloring. The original exterior remains pinned.

**Precise scope:** minimum internal degree five, globally private designated edge per internal triangle, every double-receiver edge has at least two internal pages, at most two exterior receivers per internal edge, maximum host degree nine, K4-free. The minimum-degree-six variant needs neither internal-page lower bound nor receiver cap. The degree-five result genuinely extends the older minimum-degree-seven and exposed-degree-two results; cores with minimum degree four and many nonprivate interactions, or double edges with only one internal page, remain separate.

## Three fresh archive roots

- [July S71 flip-rank subcube phase transition](https://github.com/eliottcassidy2000/math/commit/dfd46d3b51b7af70d5847ddbff7ed47b6af7aec0) shows why a fixed balanced cut can be insufficient before a counting obstruction; we instead allocate a whole named endpoint bank by exact Hall rather than guessing a uniform bipartite orientation.
- [July S333 nested map-graph cut/cycle split](https://github.com/eliottcassidy2000/math/commit/f8b5054061a30ecf1292a13b7133dbb025dd0dc6) treats vertex stars as the natural incidence moves, which is exactly the one-sided group charge here.
- [July S14 chain-coarsened B5 deficit](https://github.com/eliottcassidy2000/math/commit/4d18ea83ad72484e7e4bcfef47fe3d9db7297cb4) reduces cost by charging grouped paths rather than individual danger bits. Here one endpoint charge pays both receiver demands, and the degree deficit is counted on actual private pivots. That older numeric experiment is inspiration, not a lemma used in the proof.

The result is a new reducible-core theorem in the bounded-degree selector program, not the unrestricted Erdős #151 proof.

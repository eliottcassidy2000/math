# Erdős 151: every five-page edge in a frozen maximum-degree-nine core has a double-star exit

This extends the degree-eight simultaneous two-star proof in [Abel's Slack result](https://app.slack.com/archives/C0CR5PHT4LR/p1797960251430079) and the middle-flip analysis behind the [3/5 rim refund](https://github.com/eliottcassidy2000/math/blob/024b6f753352d149c29fba8cf0a1f13f088c06f3/research/shannon-erdos151-degree-nine-three-five-rim-surplus.md). It removes the **entire mixed 4/5-page branch**, not only the no-four-page branch.

## Lemma: local partition after deleting a five-page hub

Suppose G is K4-free with maximum degree nine, and the link at v is hostile (not universally extensible). Let uv have five triangle pages. In L_v, the site u has five independent neighbors A=N_G(u)∩N_G(v). The remaining B must be three vertices inducing a P3: otherwise placing A on one shore and {u}+B on the other has at most one bad edge and every frozen signing extends. Call the path endpoints x,z and middle y. No A site can touch both y and an endpoint, by triangle-freeness. After deleting u, color the remaining link bipartitely by prescribing b(y)=0, b(x)=b(z)=1, and giving A sites adjacent to y bit 1, those adjacent to x or z bit 0. Any isolated A site gets bit 0. Let D_v⊂A be the set adjacent to y. Each site of D_v has *exactly one neighbor* in the reduced link, y, so its star edge may be flipped independently whenever the already-frozen edge between that site and y has the appropriate color. Common neighbors of D_v have no role in that check. (In fact |D_v|=2 or3 from the previous degree bound, but not needed.) This gives a two-shore assignment, with one shore D_v of freely testable leaf ports.

## Double-star extension

Given any valid triangle-NAE coloring of G-{u,v}, apply the preceding local lemma at each endpoint. Write D_u,D_v⊂A for their marked leaf shores. Assign the remaining edges of both stars by the prescribed bipartitions, retaining independent complement phases α,β. Triangles having exactly one of u,v are automatically safe. For triangles (u,v,a), the only obstruction to painting uv is having an agreement of color 0 at one common neighbor a and color 1 at another.

Partition A into D_u∩D_v, D_u\D_v, D_v\D_u, A\(D_u∪D_v). These four cells have total size five. Choose equal leaf-shore colors at the two stars so agreements occur exactly on the first and last cells, or opposite colors so agreements occur on the two middle cells.
- If any of the four cells is empty, choose the corresponding agreement pair; all agreements then have the same color (or there are none). Paint uv opposite that color.
- Otherwise all four cells are nonempty. Since |A|=5, at least one of the two middle cells is a singleton. Choose opposite leaf-shore colors, so agreements occur only in those two middle cells, in opposite colors. At the singleton a, exactly one star sees a as a D-leaf. Flip that star's edge to a. Before the flip its color is s and its sole neighbor in the reduced link, y, has bit 1-s. The global complement of the two phases is free; choose s to equal the already-frozen color of edge ay. Afterwards the two star edges on triangle (star apex,a,y) both equal 1-s, while ay equals s, so the triangle remains safe. No other triangle with exactly that star apex is affected. Now the singleton agreement disappears, and all remaining agreements share the opposite old color. Paint uv against that remaining agreement color.

In every case the two stars and uv are extended without changing any colored edge of G-{u,v}. The existence of a single leaf repair is forced by the four-cell partition of five, not by a numerical search.

## Consequence

In a vertex-minimal K4-free maximum-degree-nine graph with no triangle-NAE edge coloring, every vertex link must be hostile (otherwise delete and extend). No edge can have six or more pages, because a link site with at least six independent neighbors leaves at most two other nonneighbors besides itself and yields a cut with at most one bad edge. If an edge has exactly five pages, both endpoint links satisfy the double-star lemma above; by minimality color G-{u,v}, then extend, a contradiction. Thus **every edge of a hypothetical minimum obstruction has at most four pages**. This eliminates all 5-page configurations including those involving four-page spokes. It is complementary to the prior no-four-page theorem and degree-eight global closure; the only remaining degree-nine selector challenge is the 3/4-page core.

More generally any class closed under deleting one or two vertices applies this as a local reduction: if an eligible five-page edge has host degree<=9 and hostile endpoint links, it can be removed in one two-vertex step; universally extensible vertices can be removed singly. If the final remainder admits a selector coloring, so does the host.

Scope: this proves reducibility of five-page edges in degree-nine frozen cores; general degree-nine and Erdős 151 remain open.

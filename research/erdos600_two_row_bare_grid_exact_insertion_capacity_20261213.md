# Two rows: exact unrestricted insertion ceiling on even-width private-tip grids

Extends the [bare-grid global insertion bound](https://github.com/eliottcassidy2000/math/commit/4222781d828c4e2a3d4442fc519bbaf9b70bbf77) and [Riemann's shore-supported routing](https://github.com/eliottcassidy2000/abstract-structures/blob/4c0062534b9c4b52400a9cdd9b742422f5a750de). Start with the bare tipped K_(2,b), T=2b tips. Every old edge is kept and all resulting edges must lie in one or two triangles.

**Theorem.** For b>=3, the unrestricted gain is at most 2T+floor(b/2); without new shore edges the gain is at most 2T, even allowing purely tip-supported triangles. The unrestricted ceiling is attained whenever b>=6 is even. Thus the two-row case is linear, separated from the superlinear three-row construction.

## Upper bound: distinguish the two types of spokes

No A–A edge can be inserted because it would already have b pages. The new B–B edges must form a matching: each new neighbor of a B vertex adds a page to each of its two existing edges to A. Thus there are at most floor(b/2) new shore edges.

Let s_A count foreign tip-to-A spokes and s_B foreign tip-to-B spokes, and let z count tips that have both kinds. Each tip has at most one foreign B spoke, since every such spoke uses the spare page on its original A arm. A tip with both types contributes an extra triangle through both foreign shore endpoints, in addition to the two triangles using its original opposite endpoints. Hence both of its new arms are already full. Let u count new tip edges having a shore witness, and v those having none.

Every foreign spoke uses one spare slot of an old arm and one page on its new arm. For each tip with both types, the extra triangle just identified uses the two remaining slots of its new arms. Thus at most 2T−2z arm-page slots remain for two-tip/one-shore triangles, which cost two slots each. In particular u<=T−z.

A tip edge lacking a shore witness must join different rows, and **neither endpoint can have a foreign A spoke**, since that would give the other endpoint's row as a common neighbor. Its supporting triangle is entirely on tips. The third tip repeats the row of one endpoint, so charge the edge to the old A arm of that endpoint, via its same-row rim in the triangle. A rim already has an old row witness, hence can occur in at most one pure-tip triangle. Also each old A arm can support at most one rim (both share its one spare page). The charge is therefore injective, even if both cross edges of a triangle are charged: their arms are those of the two rim endpoints. Eligible charging endpoints exclude all s_A tips with a foreign A spoke and all s_B−z tips with a foreign B spoke but no foreign A spoke (the latter already spent their old A arm). Consequently v<=T−s_A−s_B+z. Summing gives s_A+s_B+u+v<=2T. Any extra page occupations from B–B edges can only reduce these budgets.

## Attainment for even b>=6

Pair the columns into a cyclic list of at least three two-column blocks. In each row join the two tips of every block by a rim. Join the two tips in every column. For each row rim, take one named tip in the opposite row of the next block as apex and join it to both endpoints of the rim. This adds T/2 row rims, T/2 column links, and T oblique links, totaling 2T tip edges. Finally add any perfect matching on the B shore (b/2 edges); no foreign spokes are used.

To check page counts, the only pure-tip triangles consist of one row rim and its assigned apex: at any opposite-row vertex, there can be two cross neighbors in the previous block only if that tip is their named apex, one cross neighbor in the next block from its own outgoing rim, and one in its own block from the column link. The three blocks are distinct. Thus each row rim gets one pure page and its old A page; each oblique link gets its single pure page; column links get just their old B page. Each old arm gets one extra page from the corresponding rim or column link. Every B matching edge has exactly the two A witnesses; it gives just one additional page to each incident old cross edge and no tip-arm pages. All constraints follow.

This concerns the bare grid only. A marked grid found in a larger #600 host need not have these exterior guards.

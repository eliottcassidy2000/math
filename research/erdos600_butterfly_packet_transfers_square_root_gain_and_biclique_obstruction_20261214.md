# Butterfly transfers give square-root gain in every uniform cap-one lift

Hadamard’s [disjoint triangle-packet transfer](https://github.com/eliottcassidy2000/math/blob/553ce9edc4b995174d7108212f395593dc7a76c0/research/erdos600_balanced_triangle_packet_transfers_20261214.md) keeps the original order and gains at the next cap even when weighted degrees are unequal. A complementary transfer uses **two triangles sharing an anchor**, leaving the anchor unchanged. Combining the two gains gives a uniform bound even when almost all triangles meet one vertex.

Let G have e edges, each in exactly one triangle. In a complete size-b lift with b≥2, let Δ be the maximum base degree. There is a cap-(b+1) lift on the same order with edge gain at least

    max(2 floor(Δ/4), e/(3Δ)−3) ≥ sqrt(e/6)−3,

with the zero-edge case understood separately. No regularity or parity mark is required. This compares only lifts on the same marked base, not arbitrary cap-b extremizers.

## Two wing edges sharing one fixed anchor

In a weighted lift write W={v:w_v≥2}, keeping all original fiber sizes in [1,b]. At any anchor v, the old induced graph on N(v) is a matching. Call a link edge eligible if both endpoints are in W. Take any pair of eligible link edges xy and ab. Move one fiber unit to each of x,y and from each of a,b, or use the opposite choice. This changes no other fiber, in particular not v, and never empties a fiber. Since the two edges sit in one matched link, there is no cross edge between their endpoints. The edge-count change is a linear weighted-degree contribution of arbitrary sign plus a *fixed* quadratic contribution 2. Choosing the better sign gives at least two edges. For several pairs in the same link, all wing supports are disjoint and there are no edges between different pairs; independent fair signs, or the separate best signs, retain the full quadratic contribution.

At a maximum-degree vertex of a uniform lift there are Δ/2 link edges, giving floor(Δ/4) such pairs. This proves the first bound. Whichever of this construction and the disjoint packet construction gives more edges may be used; they need not be placed simultaneously. The weaker bounds Δ/2−1 and e/(3Δ)−3 give the square-root inequality by taking their maximum.

## Weighted support and an unavoidable obstruction

Let L be the maximum number of eligible wing edges in a single link, and T the number of triangles with all three corners in W. If L>0, the wing theorem gives 2 floor(L/2) edges. Greedy packing of fully eligible triangles chooses at least T/(3L) triangles, because every chosen corner belongs to at most L fully eligible triangles. Pairing these and using the original theorem gives at least T/(2L)−3 edges. Thus any weighted lift with T fully eligible base triangles gains at least sqrt(T/2)−3, or more directly the maximum of the two explicit bounds. The anchor in the wing theorem need not itself be eligible.

One cannot replace T by just the number of base edges joining two eligible vertices, if the intent is to use balanced resizing supported on eligible vertices. Start with K_(m,m), and complete each cross edge with its own private page vertex; there are no other edges. This is a cap-one base. Give every original bipartite endpoint fiber size b≥2, and every private page fiber size one. All m² cross edges have two eligible endpoints, but T=0 and every anchor link has at most one eligible wing edge. In fact **every** balanced size change supported on the eligible vertices fails to increase the count. The original weighted degrees on those vertices all equal m(b+1), so the linear term vanishes. If A,B are the two shores, the quadratic term is

    (sum_(u∈A) x_u)(sum_(v∈B) x_v) = −(sum_(u∈A) x_u)² ≤ 0.

This obstruction only freezes the light page fibers; allowing them to change or making other kinds of graph edits is a separate problem. It proves why eligible edge count and positive quadratic transfer capacity cannot be conflated.

## Three archive lenses

- [Named Gauss-shell pairing](https://github.com/eliottcassidy2000/math/blob/17fec889c635afcdee6d7750133e3a2f18e07287/05-knowledge/results/named_shell_hall_pairing_gauss_20261208.md) retains the row name during cancellation; here that name is the common anchor, which erases the cross terms.
- [Ternary Berggren boundary](https://github.com/eliottcassidy2000/math/blob/17fec889c635afcdee6d7750133e3a2f18e07287/05-knowledge/results/ternary_berggren_20260925.md) uses a shared parent without identifying the children; wing transfers likewise keep the center fixed while the two child pairs move in opposite directions.
- [Rooted actual carry closure](https://github.com/eliottcassidy2000/math/blob/17fec889c635afcdee6d7750133e3a2f18e07287/05-knowledge/results/rooted_carry_closure_20261103/PHASE_49_50_51.md) distinguishes legal local operations from a coarser group readout. Here the unique page fiber, rather than the sign-average calculation alone, certifies every resulting move.

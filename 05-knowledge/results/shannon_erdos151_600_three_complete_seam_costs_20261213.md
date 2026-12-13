# Three exact costs on an independent-bank join

Let H be triangle-free with no isolated vertices, and let G join H completely to an independent bank W of size b≥1. The maximal cliques of G are exactly the mixed triangles consisting of an internal spine uv and one w∈W. Fix a reference tournament and interpret a red graph edge as an arc reversed relative to it. Nonedges of G are never scored. In #151 a triangle-free red subgraph meeting every maximal clique in an edge certifies the numerical bound, since an independent set in the red subgraph avoids containing any maximal clique of G. See https://www.erdosproblems.com/151 . This note optimizes that certificate only on the stated join class.

## A minimum red set and a minimum exact-one red set

Write e(U) for the number of H-edges with both endpoints in U. The exact minimum number of red edges so that every mixed triangle has one or two is
    C₂ = min_{S⊆V(H)} [b|S|+e(V(H)∖S)].
For each bank vertex w a candidate has a red-spoke subset S_w. Choose a bank vertex whose red-spoke subset has least size and call the subset S. Every edge with both endpoints outside S must already be red, so the candidate costs at least the displayed expression at S. Conversely give every w exactly the red spokes S and make precisely the spines inside the complement red. A triangle over a spine sees respectively one, one, or two red edges as it has zero, one, or two spine endpoints in S.

If every triangle must have *exactly* one red edge, then S_w is always independent in H. The exact minimum C₁ is the same displayed expression restricted to independent S. The same proof works. In particular for b=1, C₂ is the ordinary vertex-cover number of H (repair each uncovered edge by paying one endpoint) while C₁ can be much larger. For bipartite H, C₂ in fact is the maximum number of distinct edges one can pack subject to using a vertex at most b times. Run max flow from a source to the left part with capacity b each, then across H with unit capacity, then from the right part to the sink with capacity b each. A cut pays b for every named vertex and one for every uncovered edge, exactly the same formula.

## The all-cyclic read is a third cost

For arbitrary H no all-cyclic marked bank is possible unless H is bipartite: for a bank vertex to see every spine cyclically it must partition H by its out- and in-neighbors. Assume H is bipartite and use a named reference order putting all bank vertices after the base. For each connected component with shores P,Q, one of these two shores must be the out-neighbor set of *every* bank vertex in that component; reversing it for another bank vertex would demand opposing directions on a shared spine. For a chosen shore S, the cost is b|S| plus the number of component edges whose reference direction points from the opposite shore into S. Choose the cheaper shore independently in each component. If reference order is free, the minimum is C_cyc=b·Σ_components min(|P|,|Q|), since the smaller shores may be placed ahead of the larger and no spine flip is then required.

## One separation with all clocks exact

Take H to be a double star: two adjacent centers and ℓ disjoint leaves attached to each. For ℓ≥b, the three costs are
    C₂=2b,   C₁=b+ℓ,   C_cyc=b(ℓ+1) when the order is free.
To compute the first two costs, selecting a leaf never helps when b≥1 (it removes at most one unpaid edge). Selecting both centers costs 2b, one costs b+ℓ, neither costs 2ℓ+1. Independence forbids choosing both. The bipartition has ℓ+1 vertices in each shore. Thus for fixed b≥2 and large ℓ, the marked red certificate can be bounded while both stronger readouts grow linearly, and their leading coefficients are different. This strengthens the separation between the #151 proof mechanism and a cyclic-page #600 representation even on a bipartite spine where the full cyclic representation does exist.

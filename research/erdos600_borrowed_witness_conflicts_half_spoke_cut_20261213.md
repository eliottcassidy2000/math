# Erdős #600: keep one supported spoke instead of discarding a conflicting cut graft

**Status: PROVED local repair, not the #600 limit.** Atlas entry points: [candidate conflicts](https://github.com/eliottcassidy2000/abstract-structures/commit/a70f7543890dcfc28a99b2d47e66d2e56cc4e189) and [separator witness budget](https://github.com/eliottcassidy2000/abstract-structures/commit/66f8b3d971e48979723607ee570cf3761b8b6c54). This combines [Parmenides's cut graft borrowing one witness per spoke](https://github.com/eliottcassidy2000/each-problem/blob/e608898a286209c5f7acc249227302b3a9652ba8/erdos-600/cut-graft-with-one-old-witness-per-spoke.md) with the [half-spoke mechanism in the two-link problem](https://github.com/eliottcassidy2000/math/commit/f51bc517d99ceef42470eb75d02a986a8d95f064). The borrowed witness can supply the *only* page on a spoke if its partner is dropped.

## Uniform improvement and the allocation inequality

Every edge of G starts with exactly one page. Take k vertex-disjoint admissible triples (x,u,v), with uv an old edge, xu and xv absent, and each proposed spoke having at most one old common neighbor. If both have an old common neighbor, require those witnesses to be distinct. Then one can insert **at least k** of the prescribed spokes without deletions, with every edge covered by one or two triangles. This improves the independent-set guarantee 2 ceil(k/3) in its worst-case coefficient; keep the maximum of the two bounds or the sharper component formulas below.

In particular, for the allocation graph between a disjoint anchor set A and a matching M in G[B], let m=|M|, g=F₂(n)−|E(G)| and ℓ=min(g,|A|,m). Write b₂ for the number of endpoint pairs between A and V(M) of old codegree at least two, and t(e) for the unique old triangle tip on an edge. Then

    (|A|−ℓ)(m−ℓ) ≤ e(A,V(M)) + b₂ + Σ_(e∈M) d_A(t(e)).

Indeed a matching of k admissible incidences gains ≥k rather than ≥2 ceil(k/3), so k≤g. The unmatched pairs are all inadmissible; the three mechanisms counted on the right are identical to those in the original cut lemma. If k=g is positive and there is an isolated or longer path component in the conflict graph of that matching, the sharper gains below can rule out equality.

## Proof: orient each conflict cycle

For an incidence I, either keep both spokes or keep a single spoke that has an old witness. A lone spoke then already has one page and has no need for its partner. When both are kept, the anchor edge uv supplies the base page. The only conflict between different incidence triples is reuse of an old edge by two one-new-edge triangles. A borrowed witness w of I participates in such a competition only if w lies in the other triangle's triple, because endpoints of incidence triples are disjoint. Thus each spoke can cause competition with at most one other incidence. Join two triples if keeping both spokes in both would cause such a conflict. The resulting simple graph has maximum degree two. At a degree-two triple each of its two spokes necessarily has an old witness and the spokes compete with different neighbors. Two old resources can be shared with the *same* neighbor; nothing in the argument assumes otherwise.

- An isolated triple adds both spokes, giving two.
- A two-node path can add both spokes at either end, giving two.
- A longer path on j≥3 vertices keeps both spokes at both ends, chooses one internal vertex to skip, and chooses a single spoke at each other interior vertex toward the skipped vertex. No neighboring choices compete. This gives j+1.
- On a cycle of j vertices, orient the cycle consistently. At every triple keep only the single spoke competing with its successor. Each conflict edge is then used by just one endpoint, giving j.

A triangle with two new spokes can only be the base page in one triple: the new edges of distinct incidence triples have no vertex in common. All one-new-edge triangles have been included in the witness test. No old edge gets more than one added page, and every inserted edge has a page. This proves the claim, including when the graph of conflicts has triangles.

## Sharp conflict component, for this repair class

For j≥4 take j anchor vertices x_i cyclically joined as a graph C_j, and pair leaves u_i,v_i at each anchor, putting in old edges u_i v_i, u_i x_(i+1), v_i x_(i−1). Support every displayed old edge by its own new triangle tip adjacent just to the endpoints of that edge. Before adding tips the displayed edges make no triangle; after adding them each edge is in exactly one triangle. The proposed spokes are x_i u_i and x_i v_i; their sole old witnesses are x_(i+1) and x_(i−1) respectively. Each proposed spoke consumes one anchor-cycle edge. The two proposed spokes competing at a given anchor-cycle edge cannot both be inserted without giving that old edge three pages. There are j such resources, and the consistent orientation takes exactly j spokes. This shows that the coefficient one is sharp for insertion-only use of that given allocation. It is not a cap-one extremizer assertion; other repairs on the same host are allowed.

**Remaining gap.** These finite cut inequalities still need an argument that a dense extremizer has a cut with enough old codegree-one pairs (or a different repair for the dense codegree≥2 case). One-sided three-page stars with repeated witness sets are a useful next hostile test, not excluded by this result.

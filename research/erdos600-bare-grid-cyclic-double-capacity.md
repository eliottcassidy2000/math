# A bare private-tip grid gains two edges per cell

The [six-edge 2×2 cell](https://github.com/eliottcassidy2000/math/commit/f2a18b9a16668d47fb4f9405ed0940d7cc7f5f7a) packs at six edges per four cells, but disjoint cells are not optimal for wider bare grids. Use the [marked shared-arm viewpoint](https://github.com/eliottcassidy2000/abstract-structures/blob/2b7d7977a5e3c9cc453eeae8e4b0ce522bd1cffa) to route the whole grid.

Let the h rows R_i and b columns C_j be joined completely, with a tip T_ij on every cross edge R_i C_j adjacent only to those endpoints. The three sets are each independent, so all old edges have exactly one page. Assume h≥2 and b≥3 (transpose if b=2 and h≥3).

**Repair.** Interpret the columns cyclically, and let σ be any fixed-point-free permutation of the rows. Add all hb spokes T_ij C_(j+1). Also add all hb tip edges
`T_ij — T_(σ(i),j+1).`
The result has cap two and no unsupported edge. Thus the gain is **2hb** on the same vertices with no deletions and no added shore-to-shore edge.

## Page ledger

- Each old cross edge R_i C_j gains exactly one page, through T_(i,j−1).
- The old arm T_ij R_i gains exactly one page, through the new spoke to C_(j+1). No tip edge uses this arm because its two tip endpoints are in different rows.
- The two column arms at T_ij meet different adjacent tips. Its incoming tip edge shares C_j and its outgoing tip edge shares C_(j+1). They do not share another column, since b≥3. Thus each old column arm gains one page; each new column spoke has one page through R_i and another through the outgoing tip edge.
- The tip edges form a disjoint union of cycles: the permutation (i,j)→(σ(i),j+1) has no one- or two-cycle. Each tip edge has one column page. It gets one more only if its cycle has length three. Such a triangle is permitted, because there is no second tip-only triangle on any edge and the two tip endpoints have no common row.

## Exact for the shore-supported menu

Keep old edges, do not insert edges entirely within the shores, and require every added tip-tip edge to have a shore vertex as a common neighbor in the final graph. Then **2hb is optimal**. Every new tip-to-shore spoke forces one additional page on a cross edge using the tip's original other-shore arm, and one page on that arm. Thus the number s of spokes is at most hb. The 2hb old arms furnish at most 2hb−s remaining page slots after those forced uses. Each new spoke furnishes at most one additional slot beyond its already forced page. Consequently at most 2hb slots remain on all arms/spokes combined for triangles supporting tip-tip insertions; each such insertion consumes two slots at a common shore vertex. There can be at most hb such tip edges. Tip-only pages without any shore support are not counted in this menu. The cyclic construction attains both bounds, in contrast to the 2×2 case where consecutive two-column sets have two common columns.

This is a bare-grid theorem, not an exterior-guard theorem for grids found in near-extremizers. In particular assigning an exterior page to an already saturated new spoke would break the proposed move.

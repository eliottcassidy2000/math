# Exact wedge survival on complete support grids

The [open-wedge exchange](https://github.com/eliottcassidy2000/math/commit/b2bada44d6100739264b679f444b57b448381f0d) and the [six-cell no-touch obstruction](https://github.com/eliottcassidy2000/math/commit/d2bbd1281966d90aa5500741943bee7bbd6497ce) give a safe exchange on a K_(2,3) chart of simple mates. The same mechanism gives an exact *count of how many exchanges survive*, with no cardinality restriction on blockers. We keep each wedge as its own named exchange; these are not claimed to be distinct vertex sets if a larger framework identifies some labels.

**Theorem.** On a complete r×c support chart, r,c≥2 and every mate simple, define
    F_b(t)=b·binom(floor(t/b),2)+(t mod b)·floor(t/b).
At least min_(0≤x≤rc) [F_r(x)+F_c(rc−x)] open wedges cannot be blocked by any simultaneous collection of free edges. This is sharp in the local incidence model with no exterior degree cap. With degree caps it remains a valid lower bound; no realization of an arbitrary host graph is asserted.

| chart | unavoidable surviving wedges |
|---|---:|
| 2×2 | 0 |
| 2×3 | 1 |
| 2×8 | 6 |
| 3×5 | 7 |
| 4×4 | 8 |
| 4×5 | 13 |

## Free-edge compatibility converts the problem to a two-color margin

At a representative (a,b), a row-role blocker meets a different *row mate*, while a column-role blocker meets a different *column mate*. The representative cannot have both roles: any such two mates are joined by their forced free edge in a complete chart, and would form a triangle. The two mates on the same side of a wedge cannot themselves be joined by a free edge because they share a forced free neighbor on the opposite side. Hence each wedge centered at a row needs one of its two cells to use the column role, and each wedge centered at a column needs one cell to use the row role. If some cell uses neither, assign it either hypothetical role; this only weakens the count.

With x row-role cells, if row i has a_i of them, all binom(a_i,2) of those wedges survive. Likewise if column j has b_j column-role cells, at least binom(b_j,2) wedges survive there. Each sum is minimized by distributing its roles as evenly as possible, by the strict improvement of moving one unit from a larger bin to a bin smaller by at least two. This yields the bound. The counts of row-centered and column-centered wedges are disjoint.

## Simultaneous attainment in the local model

For every x, choose balanced row-role row counts a_i by assigning floor(x/r) or ceil(x/r). Along a cyclic list of the c columns, give the first row a_1 consecutive columns, the next row its a_2 consecutive columns immediately afterward, and so on. Each row uses distinct columns, and every column receives floor(x/c) or ceil(x/c) chosen cells overall. Thus the column-role column counts are balanced too. For each row-role representative choose all its nonincident row mates as blockers, and symmetrically for column-role representatives. The forced edges between mates are bipartite; a representative connects to just one side of that mate bipartition and to its own two different parent contacts. There are no representative–representative edges in this construction. No triangle can be formed: a triangle with one representative and two mates would require both roles; a triangle involving an original parent would need the representative to attach to its own mate, which it does not. Exactly the monochromatic pairs counted above are uncovered. This proves sharpness of the *uncapped local witness model*; mates can acquire degrees too large for the degree-nine host.

## Sparse check and the distinction from the square boundary

For a simple bipartite support graph of degree at most two, paths and even cycles behave differently. Traverse each path or cycle in order. At a degree-two support vertex, use the representative of the next edge to block its wedge through the mate of its preceding neighbor. Each representative is used at most once, and each such mate receives at most one new blocker. These edges are triangle-free with the forced chart, and no one of them can cover two wedges because a tagged mate is on just one required side. Same-side mate edges cannot act as blockers, due to the common forced mate. Thus the minimum number of outside edges covering all wedges in this class is exactly the number of degree-two support vertices. In a four-cycle the same four choices cover the square variants as well.

The [51-blocker certificate](https://github.com/eliottcassidy2000/math/commit/a5e15f24b7fb65ef7500fe486d66d5f985ce7b46) saturates the *squares* of K_(4,5) minus one support and leaves a wedge. That deleted corner is a genuine additional mark: on an incomplete chart, one representative may have both roles if the two chosen target mates lack their forced cross edge. Therefore the complete-grid count is not to be applied to a missing-cell chart by simply replacing rc with its number of occupied cells.

# Pin the reserve triangle before packing the XOR bank

For fixed t≥2 and sufficiently large r, write d=t+1 and m=ceil(dr/2). If the known forbidden graph has maximum degree Δ, the exact adaptive no-reread budgets remain
```
m+t+1   when dr is even,
m+t     when dr is odd,
```
under the sufficient condition **2(t+1)Δ+t+5<r**. This improves the coefficient t+2 in the [forbidden-chord theorem](https://github.com/eliottcassidy2000/math/blob/72fd6613508263903fdb4576d4b0ba8944444f4d/research/dark-circle-exact-adaptive-budget-forbidden-chords.md) at odd degree parity. The forbidden pairs are known before any query, not erased in flight.

At even parity, pack the ordinary degree-d bank by the existing two-site swap; its condition is only 2dΔ+d+1<r. At odd parity, take the [three-reserve bank](https://github.com/eliottcassidy2000/math/blob/5826735ae7a25fe79cef225e06cb8c3b43579711/research/dark-circle-adaptive-error-budget-exact-odd-frontier.md) **without adjoining** its contingent triangle. Its three reserve vertices have no edges to one another in the bank. Choose any allowed triangle in the physical pair graph and pin the three reserve images there. The triangle exists: choose an allowed pair; among the other r−2 sites it has at least r−2−2Δ common allowed neighbors.

Among relabelings respecting those pins, minimize the number of forbidden overlaps. Any overlapping bank edge xy has at least one unpinned endpoint x. Swap the physical images of x and an unpinned site w that is neither x nor a bank neighbor of x. This excludes at most d+4 sites for pins, x and its neighbors. For the edges at x, at most dΔ sites w have an image forbidden from some current image of a neighbor of x. For the edges at w, at most dΔ sites w neighbor the preimage of a forbidden neighbor of x's current image. Our inequality makes an eligible w exist. The swap respects the pins, introduces no forbidden overlap, and removes xy. Thus a minimizer has no overlaps, with all three contingent comparisons still available on their pinned triangle. The rest of the decoder uses just the bounded set of varying labels and fresh common references, as in the earlier theorem. There are r−Δ−O_t(1) choices for each such reference. The complete-board lower bounds still apply by restriction.

The key distinction is that contingencies must be **available** but don't have to count toward the degree of the object that is switched. In particular the swap argument never moves one of the three marks. This is not a claim that the sufficient forbidden-degree threshold is sharp.

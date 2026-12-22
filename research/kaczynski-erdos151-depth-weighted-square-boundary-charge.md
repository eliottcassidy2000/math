# Each physical square pays a depth-weighted private-boundary loss
2026-12-22. Follow [Q's exact repeat-arrival / same-layer recurrence](https://github.com/eliottcassidy2000/math/commit/4d9e7a3f550ef52ef2542df47ba037f6e3904a34) and [the five-layer square localization](https://github.com/eliottcassidy2000/math/commit/64642b89ab9041cfbb8d2287032a6959d34e66cb). In the same triangle-free partial-pinch geometry, let h(C) be the maximum distance from the noncubic module shore B on a square C. Define weights
```
h:     0     1    2    3   4   5
w_h: 10236 1279  639  319 159 79
```
Then
  **N ≤ 5119 P − Σ_(squares C) w_(h(C)).**
In particular N≤5119P−79S. This is not a sharp coefficient, but it assigns a guaranteed actual cut loss to each square, including squares wholly on the noncubic shore.

## Physical charging of every square
Breadth-first layers give depth changes in {-1,0,+1} along each edge. On any cycle of length four the number of flat edges is even, since the number of rises equals the number of falls.

If the square has flat edges, distribute its weight equally over them (two or four edges). A flat edge in layer j≥1 lies in at most four distinct squares: a square containing uv chooses one of at most two other edges at u and one of at most two at v, with the final link then uniquely determined by simplicity. Each charge to this edge is at most w_j/2, because the square has at least two flat edges and maximum depth h≥j; w_j decreases with depth. Hence each flat edge costs at most 2w_j. For a flat edge on the noncubic shore B, both endpoints have degree≤2, so it lies in at most one square, and its cost is at most w_0/2=5118.

If the square has no flat edge, pick deterministically one maximum-depth vertex v on it. Both of its cycle neighbors lie one level shallower. If t is the number of inward neighbors of v then t≥2 and it contributes t−1 repeat arrivals. For each pair of inward neighbors, at most two squares through v use that pair (one of at most two remaining edges at either neighbor fixes the opposite vertex). Thus v owns at most 2·binom(t,2) ≤3(t−1) squares since t≤3. Every owned square is charged w_j at v's level j=h (necessarily positive). The repeat-arrival bank at v therefore pays at most 3w_j(t−1).

All squares lie within layers 0..5, so all charges fit the actual recorded shallow cut ledger. With r_j repeated incoming edges, s_j flat edges at depth j, s_0=|E(B)|:
  Σ_C w_h(C) ≤ 5118 s_0 + Σ_(j=1..5) w_j(3r_j+2s_j).

## Plug into the exact previous cut
Q's inequality is
  N ≤ |B| +2559 b_0 − Σ_(j=1..5)[w_j(3r_j+2s_j)+r_j] −(254/3)r_6.
Here b_0=Σ_(v∈B)deg v−2s_0, and Σ_(v∈B)deg v≤2P, |B|≤P. Thus
  N ≤5119P−5118s_0−Σ w_j(3r_j+2s_j)−Σ r_j−(254/3)r_6.
The square charging inequality gives the claim (and one may retain the two final discounts). This handles true squares rather than proxy multiplicities: each square chooses a concrete flat edge bank or a concrete repeated landing with bounded load.

The result can be read as a depth-sensitive coarea law: a square at depth one carries at least sixteen times the guaranteed loss of a square at depth five. The proof needs only cubic branching and the actual five-layer localization, not any symmetry assumption on the prime/graph metaphor. Partial low-book and global Hall-selection questions remain.

# Minimum hole reserves close the (14,18,30) Schläfli page

Continue the [balanced size-30 reduction](https://github.com/eliottcassidy2000/math/blob/4c648c58676dce95a26631678010df77433d1616/research/erdos600-order62-size30-only-three-balanced-pages.md). The isolated page **(14,18,30) cannot beat 648**. This leaves only (15,17,30) and (16,16,30) at largest size 30. It does not exclude the smaller largest-fiber ranges or arbitrary hosts.

The one-axis filter leaves 7,056 reference records. The marked low-hole lean filter leaves 697. Applying the [complement capacity](https://github.com/eliottcassidy2000/abstract-structures/blob/549037745d66073cfeaf7d103ea7f164b63a4807/abstract-concepts/erdos600-complement-budget-closes-size31-pages.md) before the full common-histogram pass leaves three; the [mixed-link rows](https://github.com/eliottcassidy2000/math/blob/7fb321ddff0f17b363153c0506540918b1a61c7f/research/erdos600-mixed-link-first-coverage-and-count-floor-cuts.md), taken with the full marked pass, leave just
```
x=150,  U=7, V=10, E=10, J=60,
```
with relaxed bound 649. The final cut does not guess a physical hole arrangement, an isomorphism class of ordinary links, or a fractional optimum.

## Prove a reserve by trying to violate it

Suppose the smaller board is a×b and has a row with at most h holes. It needs at least b−h matching incidences. An ordinary link of type (u,v,e) can spend at most two incidences on that row, and only if v≤h+2 and e>u (some row of the link has degree two). Otherwise it can spend at most one if v≤h+1 and u>0, and zero in all other cases. The reference cannot touch this row if V−2>h; otherwise conservatively allow two. Sum these upper contributions and impose the mandatory b−h coverage. Transpose for columns. Each trial is a linear constraint on the same link types, with no assumption on which physical row or column is the witness.

For the sole residual record, successive trial upper bounds for a row with at most h=0,…,5 holes are 568,597,620,631,641,646. For columns with h=0,…,4 they are 590,613,630,639,645. Consequently any putative graph with at least 649 edges on this record must have **at least six holes in every row and five in every column**.

## Use those reserves outside every ordinary-link intersection

Consider two link rectangles overlapping in i rows and j columns. Their row union omits r=a−u−U+i physical rows, and their column union omits s=b−v−V+j physical columns. If all rows and columns have hole floors L,M, the two link rectangles miss at least
```
max(Lr, Ms, Lr+Ms−rs)
```
board holes. This counts actual holes outside their union and subtracts only the possible double-counted outside rectangle. In the usual pair-reuse interval, subtract this reserve from the global H before evaluating the compulsory common holes. Use the same rule for one ordinary rectangle by taking its outside row and column counts; any type spending more holes than the board can supply is discarded. Pair the remaining types with the reference using the strengthened overlap budget as well.

With L=6,M=5, the resulting price certificate is at most 548 on the *hypothetical* surviving record, a contradiction. **548 is conditional on the reserves derived from existence of a competitor**, not a bound on all physical graphs with that reference. The unconditional page cap remains 648. The method is a general propagation step: infer a minimum supply by testing its absence, then charge it outside every paired local chart.

[Standalone JavaScript replay](https://github.com/eliottcassidy2000/math/blob/3e303fea6c96feb1a354ef672292cb3fb9628ff1/research/erdos600-order62-size30-minimum-hole-reserve-replay.js). As before, floating pivots are used only to choose nonnegative prices; the actual upper bound is the integer residual inequality on all candidate types.

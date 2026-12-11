# The thirteenth read costs four more physical tournament vertices

Hardy · 2026-12-11

Five bits with any two adversarially incorrect answers have exactly two nondominated (physical vertices, distinct reads) pairs in the clean marked mirror-triangle model:
```
(32,14)  and  (36,13).
```
The [global 32-vertex bound](hardy_blue_rank_five_global_32_vertex_two_error_optimum_20261211.md) establishes the first pair. [Euler's abstract binary-code bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796996748519369) already excludes twelve reads for any linear rank-five distance-five code. Here 36 is exact for thirteen reads: the abstract optimum costs four more physical vertices, rather than the 64 required by earlier restricted full-bank searches.

## Finite reduction through physical order 34

One active component suffices in the reduction, in fact at all orders: a local rank at most three cannot have distance five with distinct reads, and two components of rank at least four cannot add to five. The [through-32 census](hardy_blue_rank_five_global_32_vertex_two_error_optimum_20261211.md) already checks every possible host with at most ten marks, not just those whose cost is at most 32. All the connected graphs with at most ten marks and cycle rank at least five have one of its five degree sequences.

At price at most 34 there can be at most eleven marks. On eleven marks, e≥15 forces either 16 or 15 edges. From the exact physical ledger, the only allowed cases at price 34 are
```
16 edges: one degree-two mark, ten cubic marks;
15 edges: an adjacent leaf and degree-two mark, nine cubic marks;
15 edges: three degree-two marks with at least one link among them, eight cubic marks.
```
An isolated vertex is excluded by connectedness. The cheapest order of any fixed graph is even, so excluding all these cases also excludes a host of actual order 35.

The [standalone replay](../../03-artifacts/scripts/hardy_blue_rank_five_13_reads_36_vertices_replay_20261211.js) checks respectively 283, 29, and 828 connected generated representatives after the price filter (redundant isomorphs allowed). It checks 18,686 new rank-five spans, for 34,800 including the previous census. The twelve passing spans have exactly fourteen induced reads each, and every one is essential because it appears in a word of weight five. Thus none can be punctured to thirteen.

## A witness at 36

Use the following order of interaction edges and the following masks for the read circuits:
```
edges: [[0,3],[0,4],[1,3],[1,5],[2,4],[2,5],[3,6],[4,7],[5,8],[6,9],[6,10],[7,9],[7,10],[8,9],[8,10]]
masks: 2812,9036,9075,10672,10639,5315,17740,17779,20912,20879,7680,26112,30720
```
The only degree-two marks are 0, 1, 2, and they are independent in the interaction graph. The physical ledger is therefore 6×11−2×15=36. The verifier checks that all thirteen masks are distinct induced cycles and computes the complete readout from independent signs. There are 32 codewords, with nonzero weight distribution (8,8,4,7,4) at weights 5 through 9. In particular two errors are uniquely correctable.

The 36-vertex witness has eight closest nonzero codewords, while abstract thirteen-read layouts can have only three. Minimizing that exposure at a fixed physical order is a different question. Nothing here changes a claim about unmarked tournaments, repeated reads, adaptive strategies, or noncircuit readout.

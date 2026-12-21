# The exact all-dimension local-coordinate fault law

This extends the [two-shore crown result](https://github.com/eliottcassidy2000/math/blob/7b02fe4d229940873d92e86c7c3182fa4b11265a/research/gauss-gilbreath-crown-two-shore-all-faults.md) to any number of coordinates and shared faults.

Let X be a known finite subset of a product of d alphabets. A query returns one named coordinate, with independently faultable repetitions, and at most t replies may be false in the whole process. Require that some x in X has, for each coordinate j, a neighbor y_j in X differing from x **only** at j. Then the exact budgets are:

| Model | Worst reads |
|---|---:|
| Fixed | d(2t+1) |
| Adaptive, truthful transcript but must tolerate t lies | d(t+1) |
| Adaptive, against t lies | **d(t+1)+t** |

The same adaptive strategy realizes both adaptive optima. Queries that mix coordinates, repeated use of a permanently bad sensor, and arbitrary binary coarsenings that cannot read the whole coordinate are different models.

## Upper bound

Process coordinates in sequence. Enter coordinate j with the actual unused lie budget r, known once all earlier coordinates are decoded: subtract all discrepancies with their true values. Maintain every coordinate value consistent with r wrong answers, and stop at the first time only one remains. If another value remained just before that final query, its count was at least s−1−r at that point, with s the final number of reads at this stage. A competing value's votes are disjoint from the winning value's votes, so the number of truthful reports for the winner is at most r+1. If the stage spends e lies the total is therefore at most r+1+e. If the value was determined on entry there are zero reads. A stage always terminates: 2r+1 occurrences suffice by majority.

Summing over stages gives at most d(t+1) truthful reports plus at most t false reports. This upper bound does not need the neighbor condition. On an honest transcript the same strategy stops after at most t+1 copies per coordinate. A fixed bank can separately take 2t+1 copies of each coordinate.

## Lower bound and delayed fault

On a truthful transcript for x, resolving the candidate y_j takes at least t+1 answers at coordinate j, since all other replies also agree with y_j. Thus every truthful transcript for that x has length at least d(t+1). Assume the protocol stops as soon as the input is uniquely determined. Immediately before the last truthful answer, another candidate y is still viable; that answer must disagree with y and must be its (t+1)-st disagreement.

Change only that final answer to the value belonging to y. The two candidates x,y now have t−1 and zero unused lies respectively (for t≥1). At every subsequent separating query, answer as one of the two candidates and charge one lie to the other. This keeps both alive for t−1 more queries. Queries failing to distinguish them spend nothing. Hence at least t further queries are needed after that last changed answer, proving d(t+1)+t. For t=0 the truthful bound already suffices. More generally, the same last-answer argument adds t to the truthful worst depth of any *particular* deterministic protected strategy: take its longest truthful transcript after pruning unnecessary queries. The lower bound compares strategies via that observable rather than inserting a new assumption about an oracle.

For fixed-bank sharpness use the pair x,y_j: their report vectors differ in precisely the slots reading j, so the radius-t fault balls can be disjoint only with at least 2t+1 such slots for each j.

## Wheel consequences

* On N disjoint Gilbreath crowns with full one-shore gap reads, d=2N: the exact adaptive budget for t lies **shared across all sites** is **2N(t+1)+t**, versus 2N(2t+1) fixed. It is important that no cross-shore secant is required.
* The two-history switch in the [ten-way wheel register](https://github.com/eliottcassidy2000/math/blob/2b52773bd117b43f8290c33a7b1f2aa1b7c62331/research/euclid-gilbreath-five-way-history-switch-ten-tapes.md) gives a binary coordinate independent of the five-way core. If a sensor can read the entire core as one symbol, this is a two-coordinate product and the same theorem applies. With raw gap/point queries the core readout is a separate unresolved optimization; the full-symbol budget is not automatically an arithmetic readout.

The relation describes possible wheel tapes only. The prime lift and its composite guards are separate questions.

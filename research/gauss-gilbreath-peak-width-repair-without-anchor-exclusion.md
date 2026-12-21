# Reducing Gilbreath fold width is cheaper than recovering the anchor

In the same P=2909 peak window [967754,968226], [eleven unindexed prime witnesses are necessary](gauss-gilbreath-peak-unindexed-prime-bank-width61.md) to exclude prime 14957573 at rank 968185. But that assignment does not have to be excluded to suppress the largest widths. The following banks keep it possible and nevertheless yield substantially narrower replay:

| Witnesses | Peak width | Row of peak | Agreement row | Unindexed prime values |
|---:|---:|---:|---:|---|
| 6 | 246 | 15 | 80 | 14957681, 14957737, 14957809, 14957897, 14958029, 14958037 |
| 7 | 192 | 15 | 80 | 14957633, 14957681, 14957737, 14957809, 14957897, 14958029, 14958037 |
| 11 | 61 | 33 | 80 | see the linked eleven-witness bank |

Six witnesses already beat the width 297 from the fortunate indexed-bit branch. A seventh witness further reduces it to 192, with the same agreement row. These rows are local certificates under the original indexed mod-4 tape, not new global wheel cutoffs. No minimum is claimed for the 246- or 192-width objective.

For comparison, the seven-witness bank's single-deletion subbanks have peak widths 246, 441, 294, 312, 439, 426, 460 in increasing order of deleted prime. Two remain below 297, and the best of those is the six-witness bank displayed above.

Use the replay in [the unindexed witness note](gauss-gilbreath-peak-unindexed-prime-bank-width61.md), substituting each bank for W. In the assignment audit verify `fit(W,14957573,menus,r-l)` rather than checking that that assignment is excluded. The proof is the same no-skipped-witness prime edge test; computing the rank of those primes is not part of it. The computational goal here is to remove the wrong *continuations*, not necessarily the wrong *indexed symbol*.

# The four fixed peak checks transfer to much weaker local wheels

Reuse the [four unindexed composite exclusions](gauss-gilbreath-peak-four-composite-checks-width61.md), with no new factor or indexed read. For each cutoff, compute the exact earliest and latest rank corridors from the original global two anchors and indexed mod-4 word. In every cutoff below, the endpoints 967754 and 968226 of the hot window are still forced by that global corridor. They are not added inputs.

| Wheel cutoff | Peak width | First singleton row |
|---:|---:|---:|
| 2909 | 61 | 80 |
| 2803 | 227 | 92 |
| 2707 | 227 | 92 |
| 2609 | 382 | 92 |
| 2503 | 1374 | 92 |
| 2411 | 1374 | 92 |
| 2309 | 1374 | 92 |
| 2203 | 1374 | 92 |
| 2111 | 3241 | 92 |
| 1999 | 4990 | 92 |

At cutoff 2411 the no-check control in the identical window and reduction mode is width **6633**, first singleton row **166**. Four checks give **1374** and row **92**. Even cutoff **1999** still agrees at row 92 with this fixed bank, though its peak has risen to 4990. The surviving true prime path is common to every tested wheel, so singleton agreement is agreement with the genuine folded row. These are local-window upper bounds, not a whole-panel threshold.

To replay use the four-check benchmark, replace setup(2909,halfGaps()) by the tested cutoff, check that E[l]===L[l] and E[h]===L[h], and keep the same 60,000-state raw guard. For the no-check control use an empty exclusion list. Caps and extra indexed bits are not used.

The matching no-check control at 1999 also coalesces: its peak is **9993** and first singleton is **row 166**. The repaired case at that cutoff therefore saves 5003 states at peak and 74 rows in this replay, rather than making coalescence possible for the first time.

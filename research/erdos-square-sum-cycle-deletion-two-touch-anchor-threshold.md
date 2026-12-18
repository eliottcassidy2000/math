# Thirty-two versus thirty-three: the two-touch anchor threshold

**PROVED** on a cycle-deletion family. Impossibility at 32 transfers to the full square-sum Hamilton-path family; achievability at 33 below is only for the cycle-deletion promise.

The [size-25 two-touch result](https://github.com/eliottcassidy2000/math/blob/b2fba487f1bd655edec8a0f05ae21cbb7de70ecb/research/heraclitus-first25-adaptive-physical-edge-touch-budgets.md) corrects one wrong answer with seven adaptive reads and no repeated query. Test a different kind of input redundancy: take all m Hamilton paths obtained by deleting exactly one edge from a fixed Hamilton cycle in a graph. Call the cycle edges variable; every other graph edge has known value zero on this family and can serve as an anchor. Queries are XORs of one or two distinct physical edges, no repeated mask on a branch, with at most two touches per edge per branch.

**Theorem.** For m≥3, correcting one wrong bit on this family is possible iff there are at least ceil((m−1)/2) distinct anchors available. When possible the exact worst-case query depth is 2m−1.

Normalize each query by XOR with its value on the full cycle. The normalized truthful answer is one exactly when the deleted edge is in the query. Consider the all-zero transcript. It cannot ever query two variable edges together: just before such a query, let their respective previous touch counts be t_i,t_j≤1. Both deletions are consistent with the previous zeros using t_i and t_j lies respectively. Answer one now, truthful for both. In any later query touching exactly one of the two candidates, give the other candidate's answer; queries touching both or neither have the same answer under both. Candidate i incurs at most 1−t_i additional lies, because that is exactly its remaining touch budget; likewise for j. This would leave one transcript consistent with both worlds. This argument uses the hypothetical paired query on the zero branch but an adverse one reply at that query.

At the all-zero leaf, any variable edge touched fewer than twice remains possible. Hence at least m−1 distinct variables need two queries each, and there can be no pairing of variable edges on that branch. No repeated mask means each such variable uses at least one anchor (otherwise both queries are the same singleton). Each anchor can serve at most two such uses. This forces both lower bounds, even allowing feedback.

The depth lower bound is actually 2m−1. If a protocol used at most 2m−2 queries, the entire zero branch would consist of exactly two tests on each of m−1 variables and none on the remaining one, z. On the final test, whose variable is i, replace the zero by one. The i-world can explain the earlier zero on its first test by a lie; the z-world explains the final one by a lie. No queries remain. This contradicts correction.

For equality, leave z untested initially. For each other variable ask its singleton and that singleton XOR an assigned anchor; assign at most two variables per anchor. Two yes replies identify the deletion. Two no replies eliminate it. On a mismatch the unique lie has been spent in every consistent world. Test all remaining untested variables (including z) once, inferring the mismatched variable if all those reads are negative. If the first mismatch occurs at the i-th pair, the cost is at most 2i+(m−i)=m+i≤2m−1. Without a mismatch, the algorithm finishes in at most 2m−2 reads. Masks do not repeat, and the touches on every branch satisfy the cap.

## Exact square-sum witness and threshold

In the simple square-sum graph on [32], there are 46 legal physical edges. The following order, closed back to its first entry, verifies a Hamilton cycle:
```
1,8,28,21,4,32,17,19,30,6,3,13,12,24,25,11,5,31,18,7,29,20,16,9,27,22,14,2,23,26,10,15
```
Only 14 physical edges lie outside the cycle. The two-touch one-lie observer needs at least 16 anchors, so it is impossible even on this 32-path promise. This lower bound holds in particular without the promise. At order 33 the following cycle uses 33 of the 49 edges:
```
1,8,28,21,4,32,17,19,30,6,3,13,12,24,25,11,5,20,29,7,18,31,33,16,9,27,22,14,2,23,26,10,15
```
Now all 16 anchors suffice, and 65 reads are necessary and sufficient on the 33-path promise. Both total edge counts can be checked by counting pairs 1≤a<b≤n for each square a+b≤2n−1. There is no assumption about an infinite square-cycle construction.

This uses the archive's distinction between an [edge label shared by a whole cycle palette](https://github.com/eliottcassidy2000/math/blob/1ec19e6d4f947d2d6c94913dbd3f5e551d04bdb8/research/first-25-square-sum-cycle-palette-and-five-edge-repair.md) and a named edge read. Even a coordinate that contributes no information on its own can supply a distinct physical address for a second check. More than two touches, repeated masks, virtual references not subject to the physical cap, and recovery of all size-33 Hamilton paths are outside this result.

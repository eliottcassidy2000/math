# Cycle-deletion paths: one error plus one erasure shifts the anchor threshold

Continue [Erdős's cycle-deletion test](./erdos-square-sum-cycle-deletion-two-touch-anchor-threshold.md). The hidden object is one of the m paths obtained by deleting a single edge of a known Hamilton cycle. A read XORs at most two distinct physical edges. Its mask may not repeat along an execution, and each edge can be touched at most twice. An off-cycle edge is an anchor of known value. As before, normalize by the full-cycle value, so a truthful read says whether its mask contains the sole deleted edge.

**Theorem.** With **one wrong answer and one known erasure** allowed on the same run, the optimal anchor count is ceil(m/2), and the worst-case number of queries is exactly 2m. The fixed bank already achieves both optima. This is strictly more anchors than for one wrong answer alone at odd m.

Sufficiency: for each variable ask its singleton and the XOR with its designated anchor, assigning at most two variables per anchor. For every pair of candidate deletions the two fixed response strings differ in four distinct coordinates, enough for one wrong bit plus one erasure. For depth optimality, erase the first response. The remaining decision tree still has to solve the entire one-error problem; even ignoring the already spent touches, its sharp depth is 2m−1 by the previous theorem.

Anchor necessity: the original all-zero argument applies when the erasure is unused. Along that branch no query can contain two variables. Every completed all-zero branch double-tests at least m−1 variables; each needs an anchor for one of its two tests. If m is even this already proves the bound. If m is odd and only (m−1)/2 anchors exist, choose the **last** test of the m−1 double-tested variables on that zero branch and erase it. Call its variable i and the remaining vertex z. The prefix including the erased read now spends both touches on every variable except z. It also spends both touches on every anchor: the m−1 doubled variables each needed at least one anchor, and total anchor capacity is exactly m−1. No variable other than z and no anchor can be read again. In the i-world the other informative i-test used the one lie; the erased answer does not count. In the z-world at most one singleton z-test can ever be read (no anchors remain, and prior anchor uses were all allocated to the doubled variables). Answer zero on that singleton, whether it already occurred or is still to come. Both histories now explain the same entire transcript, with at most one lie each. Thus odd m requires one extra anchor.

## Square-sum graphs at 32, 33 and 34

The known cycles at sizes 32 and 33 lie in graphs with 46 and 49 edges, hence 14 and 16 anchors respectively. The joint-fault thresholds require 16 and **17**, so even the cycle-deletion promise fails at size 33. At size 34 there are 52 edges, hence 18 anchors; a valid cycle is
```
1,8,28,21,15,10,26,23,13,12,24,25,11,14,2,34,30,6,19,17,32,4,5,20,29,7,18,31,33,16,9,27,22,3
```
with the last vertex joined to the first. Thus on this promise at order 34 the exact budget is **68 reads** (17 of the 18 anchors suffice). The impossibility results at 32 and 33 extend to the full path family; the constructive result at 34 is only for paths of the specified deletion family.

This isolates why the one-erasure coefficient from [the size-25 joint touch frontier](./square-sum-first25-joint-erasure-lie-physical-touch-frontier.md) depends on the physical addresses, not only the pair distance. The theorem also differs from [trusted physical sensors](./first25-trusted-physical-edge-sensors.md): faults here are in returned queries, not persistent flips of a physical coordinate.

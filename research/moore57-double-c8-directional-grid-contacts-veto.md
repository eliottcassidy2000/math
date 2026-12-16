# One named coverage bit distinguishes the double-C₈ parity alias

Consider the [only parity-invisible degree-preserving corner through 9×9](https://github.com/eliottcassidy2000/math/blob/4794901fa589ba1391f39260d63221c0c9bff6b3/research/moore57-parity-only-corner-trade-two-single-kernels.md): the affected banks both have eight packets, each split into two disjointness four-cycles, and the change complements a C₈ in each of two 4-by-4 rectangles. Independently see the [local classification](https://github.com/eliottcassidy2000/math/blob/3cb22c587daf8eb1b81cdf937f60b1a35a59da93/research/moore57-support90-two-shore-parity-repair-clique-carrier.md). The pooled parity hides it, but **one directional grid coverage bit** detects it, with no integer pooled read. A lift to two Moore completions with the same named grid and anchor blocks would require at least **56 grid cells to change contacts**, which already exceeds the defect budget and is **impossible at every same-sign edge count**.

## Directional bit

Pick any one of the eight changed packets on the first shore, and any opposite anchor shared by two packets in different disjointness cycles. Its coverage in the changed row sees just one packet in the active 4-by-4 rectangle (the other is in the inactive group). This bit therefore flips regardless of which pairing of groups is active. In the named grid it is the complement of the bit “does this five-packet have a grid neighbor in the column at this opposite anchor?” The equivalence uses the unique two-step route from the five-packet to the anchor; neither adjacency nor a pooled integer value is needed. Thus this choice works even before the two rectangles or their C₈ orientations are known. The two affected banks must be named, as in a corner erasure problem.

For a fixed changed packet, there are sixteen such cross-cycle opposite anchors. Eight change coverage from 1 to 0 and eight in the other direction: each of its two old neighbors contributes four unique cross-cycle labels, and each of its two new neighbors does the same. A within-cycle anchor links opposite blocks of one four-cycle, which have complementary columns in the old C₈, so its coverage does not change. Hence at least eight grid contacts of this packet are deleted and at least eight inserted.

## A defect bound on actual lifts with the grid fixed

Suppose two equality completions have identical named grid adjacency and named anchor blocks and differ in cross adjacency by this corner. Just the eight affected packets of one sign lose at least 64 packet-to-grid contact edges. Two of those packets cannot share a deleted grid neighbor if they share an anchor (there would be a four-cycle), and otherwise each pair can share at most one. Only eight pairs in the bank are disjoint: the two disjointness four-cycles have eight edges in total. If a grid cell accounts for r deleted edges, then r−1≤binom(r,2); summing charges at most eight coincidences. Thus at least 64−8=56 distinct cells change a contact.

The fixed named grid supplies both anchor footprints for each cell. Distinct block partitions of a footprint require at least five blocks on either side, since a new block meets each old block at most once. A changed cell therefore has a≥5 in the [signed defect ledger](https://github.com/eliottcassidy2000/math/blob/eddf8df5747bcb625686c207c91ceb399bc2f2a7/research/moore57-support90-pair-grid-freezes-packet-incidence.md). It contributes at least 12 defect units and needs negative weight at least 23. Choose 56 changed cells. A negative source of weight w=1 or 2 has defect cost C=2 or 6, respectively. If it hits r of the chosen cells, the following sharper tariff holds for every integer r≥0:
```
w r ≤ C + (2/5) binom(r,2).
```
For w=1, the margin is ((r−3)²+1)/5. For w=2, it is (r−5)(r−6)/5, nonnegative for integer r. The last term costs one potential negative-source witness per pair of cells; no pair can be charged twice because there are no four-cycles. Summing over negative sources forces a total source defect of at least 56·23−(2/5)binom(56,2)=672. No chosen cell is a negative source, and the chosen cells themselves cost at least 56·12=672. The resulting **1,344** exceeds the unconditional equality-layout budget 1320−26e≤1320. Thus the double-C₈ parity-only corner cannot lift to two completions with the same named two-packet grid and named anchor blocks, even allowing both same-sign packet graphs and all other contacts to vary. This rules out this comparison, not the 90-site equality layout itself.

### A general bound on ambiguous cells

Among t chosen grid cells at least 2·max(0,t−45) pairs lie in the same row or column, by occupancy on the two axes. Each such pair already shares its support anchor and is unavailable to the negative-source charge. Thus the same argument gives total defect at least
```
35t − (2/5)[binom(t,2) − 2 max(0,t−45)].
```
At t=54 the right side is 1324.8, so **at most 53 grid cells can have a≥5** in any 90-site equality layout. The test uses an arbitrary 54-subset if there are more; it does not assume that the displayed quadratic is monotone for every t.

### Moving grid: at least twelve named footprint changes per sign

The fixed-grid conclusion also follows immediately from the *integer* grid matching formula, so the more useful conclusion of the budget is localization when the grid itself is allowed to change. As in the [64-cell contact bound](https://github.com/eliottcassidy2000/math/blob/3c50e603859b0c9a610e410184418c19f68509c2/research/moore57-double-eight-cycle-forces-sixty-four-contact-cells.md), the 64 losing cells on either shore are distinct in the old graph: every pair of marked packet vertices already has a common neighbor, at a support anchor or through the old C₈. If 53 of these cells kept that shore's grid footprint, each would be a high target (a≥5) in the old graph, by the five-block partition argument. Assign each of the 53 targets to its one old marked packet neighbor; there are eight groups of sizes r_D totaling 53.

Pairs within each group already share D and thus cannot share a negative source other than D. They are disjoint from same-line pairs, because D has at most one grid neighbor on any row or column. Remove these eight marked packets from the generic source tariff. If D is negative it has weight one (its label is the same-sign degree minus one), contributes r_D hits and costs two. If D is not negative it contributes no negative hits. Hence the available pair charge falls by binom(r_D,2), and in the final cost the worst adjustment per group is
```
q(r) = (2/5) binom(r,2) + min(0,2−r) ≥ (7r−34)/5
```
for every nonnegative integer r. For r≥2 the gap is (r−6)(r−7)/5≥0; r=0,1 are immediate. Thus the eight groups raise the generic defect floor by at least (7·53−8·34)/5=19.8. There are also at least 2(53−45)=16 same-line pairs. Together the floor for 53 losing cells keeping their named footprints is
```
35·53 − (2/5)[binom(53,2) − 16] + 19.8 = 1330,
```
above 1320. At most 52 of the 64 losing cells can retain the respective footprint. This forces at least twelve footprint changes on each shore even when the grid is allowed to move. The two shore sets need not be disjoint.

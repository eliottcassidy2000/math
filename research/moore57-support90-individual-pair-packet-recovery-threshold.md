# Individual two-packets recover their five-packet neighbors up to a five-block trade

This strengthens the [joint 45×45 pair-grid compression](https://github.com/eliottcassidy2000/math/blob/a9e7ea7f1fb5d0904bbfd2defee9ad4ef7f02af0/research/moore57-support90-joint-packet-gram-on-pair-grid.md) at the [90-site mod-five equality layout](https://github.com/eliottcassidy2000/math/blob/31352c05c52490e8bc0c0c033344ddd4ad890c00/research/moore57-mod-five-eigenword-support-at-least-ninety.md). The input is the grid adjacency H, the named anchor cycles C±, and the named block systems N±. This does not assume the 90-site equality layout exists.

Write K± for the five-packet to grid adjacency matrices. Unlike the compressed 45×45 interactions, the F±–P block of A²+A gives a separate exact read for **each** of the 2,025 two-packets:
```
N± K± = J − (I+C±) R± − R± H.
```
Here R± map pair cells to their positive and negative anchor indices. A column means the union of the five-anchor blocks from that sign meeting the selected grid cell. The blocks in such a union are disjoint: two five-packets containing a common anchor cannot have a common grid neighbor, since that would be a four-cycle.

Any two distinct five-blocks of the same sign intersect in at most one anchor, again by girth. Suppose two disjoint block subfamilies have the same union. After canceling the common blocks, each block on the first side must meet at least **five distinct** blocks on the other side, because every one of its five points must occur and each intersection has size at most one. Thus:
* at four blocks or fewer, the union recovers the exact marked neighbors;
* if exactly five blocks on each side differ, all 25 intersections are singletons. The ambiguity is a literal 5×5 transversal, with the two possible block families as the two axes;
* larger ambiguities need at least five replacements on each side.

The two signs have the **same** number m of five-packet neighbors at a given grid cell, by Ag=10f−3g. The equation A f_+=2f_+ +5g_+ +1_P and A²+A=56I+J give `deg_H=42−5m` on P. In particular m≤8, and every cell with grid degree at least 22 recovers *both* signed packet-neighbor lists exactly from its grid star. Every remaining ambiguity has at most eight blocks per side and cannot change just one, two, three, or four packets.

If all grid cells pass this test, both deck-to-grid maps K± are recovered and the next read becomes individual again: for the cross-sign adjacency S from G+ to G−,
`N+ S=J−R+ K-^T` and `N- S^T=J−R- K+^T`.
The same disjoint-block argument applies to each column of S with at most four neighbors. This is a threshold result for marked reconstruction, not a claim that all cells or columns satisfy the threshold.

## At most 46 two-packets escape the exact individual read

Use the [joint second moment](https://github.com/eliottcassidy2000/math/blob/365ba28865c781ffd144f133a03d05fd17b8f76e/research/moore57-support90-joint-signed-packet-second-moment.md) with t the sum of same-sign five-packet degrees on either sign (0≤t≤100). Let M(a,b) be the least square sum of b nonnegative integers with total a. For the two-packets, the sum of m is 2700−5t, between 2200 and 2700. Thus their balanced square sum is 3(2700−5t)−2·2025. The amount available above that baseline is at most
`L(t)=3780−2M(t,90)−M(1710+3t,955)+8t`.
The piecewise-linear convex interpolation of M has slope at least 1 on t≥0 and at least 3 on a≥1710 for b=955. Consequently L decreases with t (its slopes are at most −3), and L(0)=560. Every two-packet with m≥5 spends at least (5−1)(5−2)=12 of this slack. Therefore at most floor(560/12)=46 two-packets escape the four-block threshold. Given the labeled five-block systems, **at least 1,979 of 2,025 pair stars recover both packet-neighbor lists exactly**. If t=100, L(100)=20 and at most one site escapes. This applies also when additional high-degree stars happen to decode uniquely; the stated counts are conservative certified lower bounds.

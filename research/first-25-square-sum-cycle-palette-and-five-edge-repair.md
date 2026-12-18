# The first-25 square-sum palette hides four cycle bits

Let G_n have vertex set [n] and an edge whenever a+b is a square. On its binary cycle space take the parity of occurrences of each square label. This is not a Hamilton-path observer and not the affine return map: each reflection x↦a+b−x transports a to b, so the composition around any closed walk based at a is the identity for even length and x↦2a−x for odd length.

**Result.** At n=25 the cycle space has dimension eight; square-label parity has rank four. Four extra named edge bits are necessary and sufficient for complete recovery, and five are necessary and sufficient if one of those edge reads may erase (the label parity reports are assumed reliable). From n=29 onward the only binary dependence among square-label reports is that the total number of *odd-square* edges is even. This last claim holds at every size, not just in the enumerated interval.

## Exact finite certificate

Edge order is lexicographic:
```
[[1,3],[1,8],[1,15],[1,24],[2,7],[2,14],[2,23],[3,6],[3,13],[3,22],[4,5],[4,12],[4,21],[5,11],[5,20],[6,10],[6,19],[7,9],[7,18],[8,17],[9,16],[10,15],[11,14],[11,25],[12,13],[12,24],[13,23],[14,22],[15,21],[16,20],[17,19],[24,25]]
```
Process edges in that order, accepting an edge in the forest if it joins different components; otherwise record its unique forest path together with the new edge. The 8 resulting fundamental binary cycle vectors, as lists of zero-based edge positions, are
```
[21,15,7,0,2]
[25,24,8,0,3]
[26,24,11,10,13,22,5,6]
[27,22,13,10,11,24,8,9]
[28,2,0,8,24,11,12]
[29,20,17,4,5,22,13,14]
[30,19,1,0,7,16]
[31,3,0,8,24,11,10,13,23]
```
With square labels ordered 4,9,16,25,36,49, the palette masks are 11, 21, 30, 30, 21, 30, 17, 55. Their span has rank four. One dependence is the odd-square cut; the other is the sum of square reports 4,25,36, the cut of S={2,3,6,7,9,10,13,14,17,20,21,24,25}. Report the five named edge bits [[1,15],[2,7],[2,23],[3,22],[4,21]]. Among the 256 XORs of fundamental cycles, the 15 nonzero ones with zero palette mask give exactly the 15 nonzero even-weight words on these five edges (this can be verified by the loop below). Thus any four of the five suffice; dimension four makes five necessary with one erasure. Two minimum-weight invisible cycles are the six-edge cycles [[[2,14],[2,23],[3,13],[3,22],[13,23],[14,22]],[[1,15],[1,24],[4,12],[4,21],[12,24],[15,21]]].

```
CYCLES = [[21,15,7,0,2],[25,24,8,0,3],[26,24,11,10,13,22,5,6],[27,22,13,10,11,24,8,9],[28,2,0,8,24,11,12],[29,20,17,4,5,22,13,14],[30,19,1,0,7,16],[31,3,0,8,24,11,10,13,23]]
palette = [11,21,30,30,21,30,17,55]
edges = [[1,3],[1,8],[1,15],[1,24],[2,7],[2,14],[2,23],[3,6],[3,13],[3,22],[4,5],[4,12],[4,21],[5,11],[5,20],[6,10],[6,19],[7,9],[7,18],[8,17],[9,16],[10,15],[11,14],[11,25],[12,13],[12,24],[13,23],[14,22],[15,21],[16,20],[17,19],[24,25]]
bank = [[1,15],[2,7],[2,23],[3,22],[4,21]]
reports = set()
for t in range(256):
    c = w = 0
    for i in range(8):
        if t >> i & 1:
            w ^= palette[i]
            for j in CYCLES[i]: c ^= 1 << j
    if w == 0:
        reports.add(sum(((c >> edges.index(e)) & 1) << i for i,e in enumerate(bank)))
assert reports == {i for i in range(32) if i.bit_count() % 2 == 0}
```

## The first phase that cannot extend

At 26 the extra neighbors are 10 and 23; at 27 they are 9 and 22; at 28 they are 8 and 21. The S-cut extends with new bits 0,0,1. At 29, edge 7–29 has sum 36 and edge 20–29 has sum 49. They demand opposite values for the new vertex bit. All old vertices lie in one connected component, so there is no freedom to choose a different old cut realizing the same edge report. This kills the second relation; the odd-square cut always survives since it is the integer-parity cut. No new square labels appear from n=25 to n=29.

At each later n, except at a new square-label threshold, the rank cannot fall (all old cycles persist) and is already maximal subject to the odd-square cut. At a threshold n=floor(k²/2)+1, k≥8, the edge joining n to k²−n exists and carries the newly visible square. The same n also joins (k−1)²−n via the previous square; this label is between 1 and n−1 since n<(k−1)²<2n. All vertices through n−1 lie in one component: connectivity continues by joining each added vertex m to s−m for any square s strictly between m and 2m, and such a square exists for m≥26 (use the next square). Closing the new edge through the old component yields a cycle with the new palette bit set. Rank thus increases by exactly one. This proves the all-size claim.

## Archive connections

[The size-25 edge observer](first-25-square-sum-path-one-erasure-bank.md) repairs a Hamilton-path ambiguity, whereas the five reads above repair a cycle-state ambiguity. [The minimum bipartite repair](first-25-square-sum-minimum-bipartite-repair-and-port-witnesses.md) removes edges; the present cut identities keep every edge and split the lost information into four hidden coordinates. [Skeletal shtuka marked transport](erdos-absolute-shtuka-dyadic-skeletal-restriction-two-coefficient-carry.md) is the precedent for retaining exactly a kernel coordinate when a scalar summary forgets it. The square-sum palette supplies a separate concrete model, not a shtuka construction.

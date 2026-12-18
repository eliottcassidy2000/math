# Three 31-site rainbow leaves: exact Steiner completion count

The [all-orders rainbow inverse](https://github.com/eliottcassidy2000/math/blob/32d8bea04339cecf7fcd090ca56c4b4c18313ae1/research/tournament-mersenne-all-rainbow-leaves-closed-midpoint-formula.md) solves each unit clock separately. Here all three clocks share the **same 31 physical sites**. We fill their three leaves jointly without changing a progression already placed in any clock.

**Result.** Exactly 62,000 labeled triples of optimal progression packings extend to a Steiner triple system on Z/31. Every extendible triple has exactly one extension, adding five nonprogression triangles. These are 62,000 distinct labeled Steiner systems with **150 arithmetic progression blocks**, the maximum possible. The statement does not impose avoidance of a separate reserved design.

## Reversible reduction

The unoriented differences split into three disjoint doubling clocks, represented by 1,3,5 under multiplication by the five powers of two and overall sign. Each clock has 155 edges. The odd-clock theorem and its necessary leave criterion say precisely that a maximum progression packing leaves a rainbow 5-cycle and that every such leaf comes from a unique packing. Thus each contributes 50 progression triangles and 744 possible leaves. A positive rainbow walk (a,2a,4a,8a,16a) in any order has exactly one start at its step of size a; one can specify it by that start and the 24 permutations of the other four steps. Its ordered positive orientation is unique: the negative steps are never positive steps of the same clock modulo 31.

A completion preserving all selected blocks is equivalent to partitioning the 15 edges in the union of the leaves into five triangles. Every added triangle is mixed across clocks: each color contains just the five edges of a 5-cycle, with no triangle. Conversely, every three-term progression lies inside one clock, because its edge differences are d,d,2d up to signs. Thus the filled system itself recovers the original progression blocks and leaves; two different extendible triples cannot yield the same labeled system. The 50-per-clock bound makes 150 globally maximal.

## Exact normalized enumeration

Translate to make the first clock's step-one edge start at 0, but keep the labels and the other two starts as marked data. There are 24×744²=13,284,864 normalized triples before pruning. For each triple of cycles, discard any disconnected union with an isolated 5-cycle and any union containing an edge in no triangle. The first check is sound since an isolated 5-cycle cannot be covered by triangles. In the remaining graph, choose an uncovered edge with the fewest common neighbors and branch over each of those neighbors. Delete the three edges of its triangle and recurse on the remainder. Each edge partition appears exactly once, regardless of which minimizing edge is chosen, because it has a unique triangle on that edge.

The [integer replay](https://github.com/eliottcassidy2000/math/blob/30dbd3f30ff9e312f7b9fa4c7fea3ecc8d0f42bf/research/tournament-31-three-mersenne-leaves-steiner-completion-replay.js) finds 2,000 extendible normalized triples, all with one decomposition. Four orders of the first clock have 80 completions and the other 20 have 84. The completing leaves use 7,8,9 distinct vertices in respectively 10, 1,110, 880 normalized cases. Translation multiplies the counts by 31: the first marked step has 31 possible starts, so no quotient has silently dropped a symmetry or doubled an orientation.

One explicit triple of leaves, read cyclically, is
     
     (0,1,3,7,15),   (0,3,9,21,7),   (9,14,3,21,0).
     
The five completing triples are (0,1,3), (3,7,21), (0,7,15), (3,9,14), (0,9,21). Their pair sets are disjoint and together are exactly the named 15 leaves. In particular this is not merely a parity or rational lift of the completion equations. No arithmetic Frobenius or all-clock extension result is asserted.

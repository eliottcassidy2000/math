# The eleven-packet Fano alias would need at least 564 full edge changes

This strengthens the [454-edge footprint of the eleven-packet local witness](https://github.com/eliottcassidy2000/abstract-structures/blob/254a0e27fa575b4af7ae77ce61b589993cb5cba5/abstract-concepts/moore57-first-genuine-parity-alias-six-switches.md). Suppose two hypothetical full named Moore-57 equality layouts contain that specific difference on the 11-by-11 marked packet corner, with the same named support and anchor blocks. Count undirected edges in the symmetric difference. The claim is conditional; it does not assert two full layouts exist.

**Unchanged-neighbor charge.** Let a vertex v lose k(v) edges (and therefore gain k(v)). Fix an old neighbor w of v whose edge to v is deleted. If z is an old neighbor of w and its whole neighborhood is unchanged, the exact Moore identity A²+A=56I+J forces z to be an old neighbor of at least one new neighbor t of v. Indeed the difference of the (v,z) equations is the change of v's row paired with the unchanged z-column; its sum is zero. For each new neighbor t there is at most one such z, since w and t have at most one common neighbor in the old graph. Therefore w has at most k(v) old neighbors whose full neighborhoods are unchanged.

Let Z be the number of zero-packet vertices whose neighborhoods do change, counting zero-packets in the old layout. Each of the 22 marked five-packets w has at least 19 old zero-packet neighbors, by the [named degree law](https://github.com/eliottcassidy2000/math/blob/6bc0932b0be7cae180af063df15453d935005da8/research/moore57-mod-five-equality-five-packet-edge-budget.md). In each sign these zero-neighbor lists are disjoint: every two marked packets of the same sign already share an anchor. Each changed zero-packet can thus remove at most two charges, one per sign. The old marked permutation pairs all 22 endpoints and each of its 11 edges is deleted. Apply the unchanged-neighbor charge with w equal to that old partner of each marked v. Then
```
sum_marked k(v) >= 22·19 − 2Z = 418 − 2Z.
```

Let B be the number of changed edges incident to marked packets. The only marked-to-marked changes are the 22 permutation-edge removals/additions: sharing an anchor forbids same-sign marked edges, and capacity one pins the marked cross board in each layout. Therefore B=2 sum k(v)−22 >=814−4Z. The original footprint separately forces B>=374 (352 typed contacts plus 22 cross changes), so write B=374+b. Let R count changed edges in neither B nor the grid-to-grid class. Every changed zero-packet has at least two incident changed edges since both graphs are regular. Such edges come either from R (at most 2 endpoints per edge) or from marked-to-zero edges in B (at most one zero endpoint per edge, at most b such edges because they are outside the original B footprint). Hence 2Z<=2R+b. Combine the inequalities:
```
374+b >= 814−4Z >= 814−4R−2b,
3b+4R >= 440,  hence b+R >=110.
```
At least 80 grid-to-grid edges change as before, disjointly from B and R. The total is at least 374+110+80 = **564**, improving the earlier lower bound by 110. If all zero-packet neighborhoods are kept fixed, the same argument gives at least **894** changes (814 incident to the marks and 80 inside the grid). If the stronger information a(w)>0 is known at any marked packet, each of its additional 3a(w) old zero-neighbors can be included in the same sum.

The extra cost comes from two-step paths into the exterior. It is not counted by the pooled grid contrast or by changes in typed coverage alone, and no achievability is claimed.

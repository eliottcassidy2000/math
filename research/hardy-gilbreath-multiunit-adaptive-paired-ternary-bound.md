# Pairing singleton arcs speeds adaptive reads at arbitrary hidden mass

For cyclic interval-sum queries on all K-coordinate weak compositions of C, with C known and 1≤C≤K, let T(K,C) be the clean worst-case adaptive budget. Then
```
C log_3 floor(K/C) ≤ T(K,C)
 ≤ (3 floor(C/2)+2(C mod 2)) log_3(K/C) + O(C).
```
For even C the leading upper coefficient is 3C/2 in base-three units, instead of C log₂(K/C) for separate binary refinement. The constants in O(C) are absolute. This extends [Gauss's two-unit paired ternary read](https://app.slack.com/archives/C0CR5PHT4LR/p1797904091152629); it is for clean interval counts and full formal recovery, not a noisy or prime-adjacency claim.

## Upper: pair all available singleton arcs

Use a ternary refinement tree of depth h=ceil(log₃ K) by splitting each contiguous arc into three contiguous near-equal children (empty children are allowed). Every live arc has a *known* integer mass. For an arc of mass at least two, read the mass of its first two children separately and infer the third. Ignore zero-mass children.

Pair the mass-one arcs arbitrarily at each level. For any pair, orient both toward the intervening clockwise gap from the first arc to the second, so each first child touches that gap. A span across the gap can sum independently chosen initial portions of the two oriented arcs, with the known masses of all intervening whole arcs subtracted. This gives exactly the clean three-query protocol for two trits:
1. Sum the membership bits for first children.
2. If the sum is zero, each trit is in two children, so one single-arc test per arc suffices. If it is two, both trits are known. If it is one, sum memberships in the first two children of each arc.
3. In that last case the new sum identifies whether the other trit is 2 or 3; a single-arc test says which arc contains trit 1.

Read any unpaired singleton's trit in at most two queries. The intervening whole arcs can include other occupied arcs: their *total* masses are already known, so there is no assumption that the gap is empty. Reorienting at the next level changes the coordinate labels of future tests, not the recovered intervals. No padding sites need to be physical.

At a level with u singleton arcs and v multiunit arcs, the cost is at most 3 floor(u/2)+2(u mod 2)+2v; since u+2v≤C, it is bounded by 3 floor(C/2)+2(C mod 2). Independently it is ≤2·3^j at level j, since at most 3^j arcs exist. Summing the latter for j<ceil(log₃ C) costs O(C); the remaining number of levels is at most log₃(K/C)+1. This proves the bound.

## Lower: two endpoints can partially enter only two blocks

Take C disjoint contiguous blocks of length m=floor(K/C), and permit exactly one unit in each block and no units elsewhere. There are m^C configurations. Every cyclic interval has two boundaries, so it partially intersects at most two blocks. Fully included blocks contribute a known constant and the two partial blocks contribute just two bits summed together. Hence every query, even adaptive, has at most three possible values on this promise. The ternary leaf count gives C log₃ m. It does not close the remaining factor 3/2.

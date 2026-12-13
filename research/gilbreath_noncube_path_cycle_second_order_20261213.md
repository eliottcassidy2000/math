# Which local patterns make a chronology fiber noncubical?

Take a uniformly random permutation of n named labels. Permit adjacent transpositions only between neighboring labels of an allowed path or allowed cycle. The swap component is its marked chronology fiber. This uses the path/cycle model of the [finite-correction note](https://github.com/eliottcassidy2000/math/commit/49d9bb19ffa479798c53b929f44dc33d936334ba), but counts the *probability of a noncube seen by a uniform order*, not the total number of marked fibers. It extends the [first-order rare-event calculation](https://github.com/eliottcassidy2000/abstract-structures/commit/dc9609c60911e11eb626dd954e777b893bdc1b49).

**Theorem.** For n≥5 the fiber is noncubical if and only if the sampled order contains either
1. a contiguous block of three consecutive labels in any order; or
2. a contiguous block of four consecutive labels in relative pattern 2143 or 3412.

In the cycle, “consecutive labels” is cyclic. Thus under order sampling
```
P(path fiber noncube)  = 6/n − 26/n² + O(n⁻³),
P(cycle fiber noncube) = 6/n − 14/n² + O(n⁻³).
```

## Local certificate

Inside a consecutive triple, the middle label can slide past either of the two others while their order stays fixed. Move it between them. The two resulting available adjacent transpositions share a position and cannot lie in a common four-cycle. Indeed the only relation between products of distinct adjacent generators of length two is their commutation at disjoint positions (check their supports on the permuted positions). At a cube vertex every two incident edges lie on a square, so the entire fiber is not a cube. Either four-pattern exposes such a triple by flipping one of its internal pairs.

Conversely, in an order without those patterns, all originally available adjacent swaps are disjoint: a pair of overlapping swaps would mark a contiguous consecutive triple. Form a block for each available pair, and a singleton for every other label. If flips of these pairs ever enable a new adjacent swap across blocks, the blocks involved cannot both be singletons. The union of those neighboring blocks is a connected label set: it contains the cross-edge and the internal edge of each two-label block. With one pair and one singleton this is a consecutive triple. With two pairs it is a consecutive four-block, and the two disjoint internal edges must partition the four labels into the two end pairs of that allowed path. Among the eight words obtained by ordering those pairs and their labels, precisely 2143 and 3412 do not already expose a triple. Both were excluded. Hence no new swaps can appear, and the fiber is exactly the cube of original independent flips.

## Second-order count

Use (n)_r for the falling factorial. Each triple event has probability 6/(n)_2. Two triple supports whose starting labels differ by one have an overlapping pair: their four-label union must be contiguous, the two unique end labels at opposite ends, so the probability is 4/(n)_3. At distance two the overlap is a singleton, and the two two-label sides may swap and independently reverse, giving 8/(n)_4. Disjoint triples fuse into two separate blocks, giving 36/(n)_4. For the cycle use the shorter cyclic distance; the displayed expansions only require sufficiently large n.

The total triple-intersection error in the second Bonferroni sum is O(n⁻³). To see this, group three selected amplitude intervals into q clusters connected by overlap. There are O(n^q) ways to locate these clusters; each overlapping cluster must itself occupy one contiguous position block. A cluster with k different triple starts contains at least k+2 labels, so the combined fusion probability is O(n^(−3−q)). Thus all terms of order n⁻² come from pairs. Distance-one pairs contribute 4/n²+O(n⁻³), distance-two pairs contribute O(n⁻³), disjoint pairs contribute 18/n²+O(n⁻³). The singleton sums differ: 6(n−2)/(n)_2=6/n−6/n²+O(n⁻³) for the path and 6n/(n)_2=6/n+6/n²+O(n⁻³) for the cycle.

The two exceptional four-patterns supply an additional 2/n²+O(n⁻³) in both models. Each fixed four-block has probability 2/(n)_3, and there are n−3 or n candidates. The two patterns deliberately have no internal triple event. Every overlap with a triple event adding at least one new label, or with another four-block, costs O(n⁻³) after summing: fusion requires at least five contiguous labels when supports overlap, while disjoint supports fuse independently. Combining these terms proves both expansions. Keeping only the overlapping triple intersections, or counting all contiguous connected four-blocks, gives the wrong second coefficient.

Cross-reading: in the archived [tree-cut matching cubes](https://github.com/eliottcassidy2000/math/commit/6bc3ba2662f5ccbb54e297fbb7033de3210e2aa2), the commuting moves also form a cube only after the relevant incidence data are retained. Here two disjoint flips can create a new neighboring move, and only the two four-block orientations record the missing second-order defect. This is an abstract permutation carrier, not a claim about the frequency of patterns on prime diagonals or a uniform-mark expansion.

## Exact replay

Group each permutation by its nonedge comparisons. Count E (triple) and S (a four-pattern but no triple); test that each class containing E consists entirely of flagged orders, while every other class has no flags and size 2^J with J its original number of adjacent allowed swaps. In 818,160 permutations (path and cycle, 5≤n≤9) the test passed. The flag counts and S counts were:

| n | Path flags | Path S | Cycle flags | Cycle S |
|---:|---:|---:|---:|---:|
| 5 | 90 | 4 | 110 | 0 |
| 6 | 442 | 20 | 540 | 24 |
| 7 | 2,690 | 84 | 3,178 | 84 |
| 8 | 19,482 | 536 | 22,928 | 544 |
| 9 | 161,602 | 4,022 | 189,630 | 4,446 |

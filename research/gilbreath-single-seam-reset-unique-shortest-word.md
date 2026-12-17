# The odd single-seam reset word is unique

The [interval search](https://github.com/eliottcassidy2000/math/blob/bbac55232d7b97f56f8563af14958b7d0f22d751/research/gilbreath-periodic-matcher-shortest-reset-interval-census.md) and the [exact lower bound](https://github.com/eliottcassidy2000/math/blob/3718bef2e880d8056841173c9f8d359b943e3858/research/hardy-gilbreath-odd-single-seam-exact-reset.md) give the optimum m(m−3)/2+2 for w=(01)^((m−1)/2)0. Here is a different proof that also shows the shortest reset word is **unique**, for a fixed input alphabet and every odd m≥3. It is 0 w^((m−3)/2) 0.

## Contract the forced steps

Read inverse intervals from a singleton. Call their two inspected predecessor positions i,j so that j−i=l is the interval length in a lift. Either predecessor decreases by one exactly when its inspected bit matches the input. If their bits agree, the only useful input moves both. The alternation holds until the first predecessor crosses the seam 0→m−1. Immediately after that move, bits differ; exactly one inspected position is at m−1 (a zero). In a nonempty proper interval, such seam states are uniquely determined by their length:

* L_l: left predecessor at m−1, right at l−1. Then l is even because the right bit is one.
* R_l: right predecessor at m−1, left at m−1−l. Then l is odd because the left bit is one.

At those states, one input increases l by one and the other decreases it by one. Apart from reaching 0 or m, that step makes the inspected bits equal. Bundle it with the forced common moves to the next seam state. The exact compressed transitions, where each listed cost includes the changing step, are

| State | Grow | Shrink |
| --- | --- | --- |
| L_l (even l) | R_(l+1), cost l+1 | R_(l−1), cost l |
| R_l (odd l) | L_(l+1), cost m−l | L_(l−1), cost m−l+1 |

The final growth from L_(m−1) costs only 1; shrinking at l=1 gives the empty interval and is not allowed. For instance, at L_l the right predecessor sits at l−1; after a growth it stays there, so it takes l common moves to cross the seam. At R_l a growth moves the left predecessor from m−1−l down to m−2−l, so only m−1−l common moves are needed. The shrink costs follow by moving the other endpoint first.

There is one seam state per length. Since costs are positive and jumps are ±1, any optimal continuation to length m is strictly increasing (remove a loop whenever a length is revisited). Before the first growth from a singleton, a non-idle move of equal letters may only lead to R₁. A first growth whose left predecessor is not at 0 makes the bits agree and needs a further seam traversal to reach L₂. Starting with predecessors (0,1) is the unique way to reach L₂ in one step. Thus the optimum starts there, takes only growth moves, and has no choice of input at any subsequent forced step. Pair the growths at lengths 2j and 2j+1 for j=1,…,(m−3)/2. Each pair costs m; the initial growth and final growth cost one apiece. The construction word from the interval-search note therefore attains the uniquely determined optimum.

Counting shortest paths in the ordinary (uncontracted) inverse interval graph verified length and uniqueness for every odd m from 3 through 101. This proof classifies reset input words, not occurrences of those words in prime residues. The seam contraction is a finite analogue of the [even-XOR phase-repair obstruction](https://github.com/eliottcassidy2000/math/blob/690342004b11ce028d526c78a316d9389ab828a8/research/gilbreath-periodic-even-parity-deletion-obstruction.md): retaining the seam phase prevents a local count from hiding a long forced segment.

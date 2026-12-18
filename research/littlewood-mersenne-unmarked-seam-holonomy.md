# Freeing the Mersenne seam: click classes and exact translation drift

Use the [odd-clock adjacent swap law](./tournament-mersenne-adjacent-swap-exact-repair-distance.md). A state is an actual rainbow leave on the N=2^m−1 clock (equivalently its unique optimal packing), not a marked start. An allowed move swaps neighboring steps anywhere on the cyclic leave, preserving the start of that two-step segment. A cost cap defines the forbidden-pair graph H on the m exponents. Write d_i=2^i.

**Exact result.** After quotienting physical translations, the components are the click classes of acyclic orientations of H, where a click reverses all incident edges of a source, making it a sink. Over each such class the number of physical components is

    gcd(N, {Σ_(i∈C) d_i : C a connected component of H}).

In particular, for every cap strictly below the top swap cost, H contains the cycle of adjacent exponents and is connected: each quotient component lifts to exactly N different physical components. At the second-highest cap, 2^(m−3)−1 for odd m≥5, there are m−1 click classes, hence exactly N(m−1) physical components (124 at m=5; 762 at m=7). At full cap the physical graph is connected.

## Quotient and drift proof

Represent the leave by a based permutation π starting at coordinate x mod N. Re-marking by moving the first label i to the end changes x by +d_i; the reverse changes it by −d_i. Re-marking does not change any physical edge. Actual allowed swaps, when written away from the marked seam, keep x fixed. Every actual move can be written that way by re-marking first.

The linear orders realizing one acyclic orientation of H are connected by allowed linear swaps: insertion sort only swaps disagreeing pairs, which are allowed when the orientations agree. Re-marking first-to-last applies a source-to-sink click. Any source can first be brought to the front by allowed swaps, because none of its predecessors in the linear order can be its forbidden neighbor. Thus exactly the click equivalence is obtained after forgetting translation.

Consider a path whose initial and final based permutations agree, and let c_i be forward minus backward re-markings of i. For an edge ij of H, set b=1 when i comes before j. A forward re-marking of i changes b by −1; one of j changes b by +1. Backward re-markings contribute opposite changes. No allowed swap changes b. Consequently b_final−b_initial=c_j−c_i, so for a loop c_i is constant on each forbidden connected component. Physical displacement is Σ_i c_i d_i. Conversely put one forbidden component first as a block using allowed intercomponent swaps, re-mark forward once through the entire block, then restore the original based permutation with intercomponent swaps. This realizes the translation by precisely its step sum. These loops generate exactly the subgroup stated above, and all fibers over the same quotient component are related by any path in the quotient.

When H is a single cycle, clicks exchange neighboring opposite clockwise-edge bits; their number k of ones is invariant and all arrangements with each 1≤k≤m−1 are connected by such exchanges. The all-clockwise and all-counterclockwise orientations are cyclic and do not occur. This proves the count at the second-highest cap. For the full cap all singletons are components of H, including the unit step, giving gcd 1.

This is different from the [based no-seam model](./tournament-mersenne-based-swap-weighted-inversions.md): releasing the mark coalesces acyclic orientations, but it does not thereby permit physical translations. The distinction is the same one that arises in a first-hit chord chart: changing the place from which one reads the walk is not moving the walk itself.

## Exact sizes at the second-highest cap

Normalize the cyclic order by writing exponent 0 first. In the forbidden exponent cycle, arc 0→1 is always forward, and m−1→0 always backward. The other m−2 arc directions read the ascents of the permutation given by the positions of 1,2,…,m−1. Consequently each physical component at winding k has precisely the Eulerian number A(m−1,k−1) of vertices (the convention here counts ascents). The drift proof gives one physical state over each cyclic order in a fixed component. An exhaustive graph replay confirmed the component-size multiplicities: m=5 gives 62 components of size 1 and 62 of size 11; m=7 gives 254 each of sizes 1, 57 and 302. For replay, rotate the normalized order to the swapped segment, advancing x by the skipped step sum; swap, then rotate back to step 0, advancing x again. Vertices are the normalized order together with x mod N.

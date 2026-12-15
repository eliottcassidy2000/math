# Counting the optimum fixed Bott probe banks, with and without labels

The [fixed all-distance benchmark](https://github.com/eliottcassidy2000/math/blob/f42df07c2043b63265c2237230fd85f3b2d02838/research/bott-complete-mixing-fixed-multiread-distance-all-orders.md) gives the minimum cost; the [simultaneous equality classification](https://github.com/eliottcassidy2000/math/blob/836b90bb7c8c648e7dfd3f2349a4577e654ed733/research/heraclitus_complete_mixing_fixed_repeats_all_distances_20261215.md) identifies the actual optimal networks. Here we count weight assignments to the named edges, not different orders of those reads. Let n≥5 and d=3k+2. The weight-k graph is a disjoint union of balanced complete bipartite components, and for odd n exactly one component instead has sides differing by one (possibly a singleton). The heavier weights are determined by the cheap graph. For k≥2 every such graph works, and for k=0 or 1 four-cycles are forbidden. These are abstract named-edge mixing banks, not physical lift coordinates.

## An exact bijection between consecutive odd and even orders

For k≥2, fix the extra label ⋆ at order 2m+2, then delete it. The balanced component containing ⋆ becomes one odd component, with the other components unchanged. Conversely insert ⋆ into the uniquely smaller side of the odd component. This is a bijection between optimal banks on a fixed (2m+1)-label set and those on the enlarged (2m+2)-label set, for both orders in range. The bijection operates on cheap graphs; the heavier weights are reassigned by the classification after deletion.

Let L_n be the labeled count in this regime, and use the same graph rule formally at the smaller orders for coefficient bookkeeping. The exponential generating function for the even counts is
```
F(z)=exp( (1/2) sum_{s≥1} z^(2s)/(s!)² ).
```
Indeed, for a component on a given 2s labels we choose its two equally sized sides in binom(2s,s)/2 ways. Take an unordered set of components. The odd series is F′(z), by the marked deletion. In particular n=(5,6,7,8,9,10,11,12) gives (70,70,1365,1365,38871,38871,1503348,1503348).

For k≤1 the even labeled count is (n−1)!! (one perfect matching). The odd count is (m+1)n!! at n=2m+1: the odd block can be a singleton or a three-site path. The first contributes n!!, and the second contributes 3 binom(n,3)(n−4)!! = m n!!. Independent exhaustive cheap-graph checks on 5 and 6 labels (1,024 and 32,768 possibilities) give 70 and 70 for k≥2, and 45 and 15 with the four-cycle ban.

## Unlabeled profiles behave differently

At n=2m the profile is just an integer partition of m, whose parts are the common side sizes. At n=2m+1, choose the smaller side s≥0 in the odd component and partition m−s. So the two profile counts are p(m) and sum_{i=0}^m p(i), respectively. The labeled parity equality is not an isomorphism-class parity equality: removing a distinguished site changes the information the orbit quotient remembers. This is the same labeling warning as in the [four-metagraph converse calculation](https://github.com/eliottcassidy2000/math/blob/017dc7408dfc1fa3f508c5cedc35ae36922220ea/research/four-metagraph-fibers-converse-equivariant-gluing-veto.md), not an identification of these networks with tournaments.

## Number of optimal named designs at larger distances

For k≥2 and n→∞ through either parity,
```
log L_n = n log n − n log log n + (log 2−1)n + o(n).
```
For even n, coefficient positivity gives L_n≤n!F(z)z^(−n) for z>0. Since sum_{s≥0} z^(2s)/(s!)² ≤ exp(2z), take z=(log n−log log n)/2 to get log F(z)=o(n). Stirling yields the upper bound.

For the lower bound, use t=floor(n/(2s)) blocks with s=floor((log n)/2) on each side, and put the remaining r=n−2st labels in pairs by their label order. For s≥2 the large blocks and residual set are distinguished by size. This gives n!/[r! t! (2(s!)²)^t] distinct banks. Now log(t!)=n+o(n), while 2t log(s!)=n log log n−n log 2−n+o(n). The remaining denominator terms contribute o(n). For odd n use the marked deletion. All logarithms are natural.

The result counts equal-cost designs at the first distance residue where large blocks are allowed. It separates total probe cost from the multiplicity of exact optimal implementations. The repository’s [staircase Smith network](https://github.com/eliottcassidy2000/math/blob/b651bd5ea0f7183952696c4fa8e56cc338948714/01-canon/theorems/THM-805-tutte-polynomial-of-the-staircase-smith-network-and-the-harmonic-measure-bridge.md) is another setting where equal local factors give a product count, whereas the [three-batch decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/ecaf11fc8d518ebc08b92775110e04b2b32bf389/abstract-concepts/odd-complete-mixing-one-lie-three-batch-decoder.md) changes the optimization itself by allowing feedback.

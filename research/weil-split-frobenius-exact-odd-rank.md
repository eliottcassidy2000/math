# The exact odd rank of a minimal two-block Frobenius obstruction

In the k-bit axis-selector model, every proper subfamily of k marked directions can admit commuting lifts while the whole family cannot. For **every odd k≥5**, the minimum rank of such an order is exactly
```
binom(k,2) + (k+1)/2.
```
For odd k≥7 the optimal support is, up to cube symmetries, the hub with matched leaves of the [diameter-two classification](https://github.com/eliottcassidy2000/math/blob/41139241094bb0fb0f825945cf5c8bd9a675f4d9/research/fermat-split-frobenius-diameter-two-star-center-classification.md). The new part is a global exclusion of distant center families at the minimizing rank; there is no diameter hypothesis. The [parity-based construction](https://github.com/eliottcassidy2000/math/blob/158ee2c5571087afd0cf09b78b8fd30651696ced/research/split-frobenius-star-parity-isoperimetric-coordinate-bound.md) supplies the upper bound. The exact even minimum is not claimed.

## Split penalty and the one possible distant shape

Let C be k distinct centers, one witnessing each missing direction, and X the actual support. Each center has one missing neighbor, so at most k points of its collective closed neighborhood are outside X. For any coordinate splitting C into a and b nonempty slices, the elementary [closed-neighborhood bound](https://github.com/eliottcassidy2000/math/blob/957e9e52ebeac2b6bb231c1e2ac6e010325ef62c/research/weil-split-frobenius-quadratic-rank-isoperimetric-bound.md) in dimension k−1 gives
```
|X| ≥ 1 + binom(k,2) + (a−1)(b−1).
```
In detail each slice of c centers contributes at least 1+(k−1)c−binom(c,2) to the closed neighborhood by staying in that slice. Adding and subtracting the k holes gives the formula.

If a,b≥2, this is at least binom(k,2)+k−2. For k≥7 this beats the odd construction; for k=5 it already gives the desired lower bound. Otherwise complement each coordinate so its minority among the centers is 1 (or so it is constantly zero). The supports of the normalized centers are pairwise disjoint. At most one is empty, and all k together use at most k bits. Thus either all supports have size at most one, or there is exactly one empty support, one doubleton, and k−2 singletons outside that doubleton.

In the latter case N[C] contains the hub and all singletons, all doubletons (those meeting a selected singleton and the center doubleton), and the k−2 distinct tripletons obtained by adding a different bit to that doubleton. Subtracting at most k holes gives |X|≥binom(k,2)+k−1, strictly above the odd target. Hence any strictly better witness bank for odd k≥5 would have to sit in a radius-one ball, where the cited classification forbids it. For k≥7 every optimizer sits there, and in that ball precisely the matched-leaf shape has minimal size. The support uses every point forced by its centers, so there is no room to add extraneous points at the optimum.

The on-ball construction has one missing singleton at the hub; all other singletons are centers, and their missing directions pair via a perfect matching. Every proper direction set has a witness and no weight-two word is a full star. A matching pair does not have all four two-bit patterns, so the theorem is stated in the axis-selector regime rather than requiring full pair projections. The star construction itself includes an edge in every direction i, and its endpoints agree in every j≠i; this alone forces a selector for i to leave all other bits constant across its two representatives. Thus full pair projections are not needed: it suffices that each direction has an edge. The minimum stated above uses this natural axis-selector regime.

Archive parallels: [marked lattice](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-integral-lattice) keeps the missing directions distinct; [clock versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/period-vs-cokernel) distinguishes pairwise compatibility from the joint cost; [exact versus noisy traces](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/exact-vs-noisy-traces) suggests retaining the center witnesses before eliminating surplus coordinates. This is the finite split-order model, not global arithmetic descent.

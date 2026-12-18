# Exact cost of physical rainbow repairs and pure translation

The [unmarked winding metric](./tournament-mersenne-circular-trade-weighted-winding-metric.md) extends to **named physical** rainbow packings by imposing one congruence. This refines the [seam holonomy](./littlewood-mersenne-unmarked-seam-holonomy.md) from possible or impossible motion to its minimum cost. In particular the price of translating a packing without changing its circular order is independent of that order and is an ordinary weighted word metric on Z/N.

## Keep the physical seam shift

Use the winding convention in the unmarked metric, and let j=0 name the distinguished step-one edge. Choose initial and target linear representatives both starting with that step. Let Δ mod N be the target start minus the initial start of this physical edge. Then add to the minimization the congruence

    −Σ_j 2^(label_j) k_j ≡ Δ mod N,

where label_j is the exponent of the step in initial position j. This is well-defined under adding a common winding because the positive step lengths sum to N.

Only a swap involving the marked step can change its physical start. Crossing step j to the right moves the marked step forward by 2^(label_j); crossing it to the left moves it backward by that amount. With both normalized order lists starting at step one, the signed number of these right-minus-left crossings is k_0−k_j: compare the periodic copies of j against the marked copy of 0 across their lifted endpoints. Summing gives the displayed congruence. Conversely the periodic inversion-sorting path realizing the unmarked formula has exactly these signed crossings, so its physical translation is the one prescribed by the congruence. The lower and upper bounds are therefore exact. Unlike the unconstrained formula, there is no claim that common rounding preserves this congruence.

## Pure translations give a cut word metric

For target circular order equal to the initial order every inversion flag vanishes. Each integer winding vector can be decomposed into nested zero-one cuts by its level sets, after removing a common constant. Its cost decomposes exactly as the sum of the cut weights of those sets; their translations add modulo N. Conversely concatenating such single-level winding repairs returns to the same circular order after each translation. Therefore the cost of translation Δ is the least sum of weights along a Cayley path on Z/N with generators

    s(S)=Σ_{j∈S} 2^j mod N,    weight W(S)=Σ_{i∈S,j∉S} w_ij

for every nonempty proper subset of exponent labels. Either winding sign realizes the corresponding translation sign, and complements have the same weight.

At 127 sites, translation 21 costs 396 via 24+124 (198 each), although its own single-cut generator costs 444. Dijkstra on the 127-element group gives the matching lower bound. So neither the shortest winding expression nor the smallest physical repair can be inferred from the binary support of the final translation alone.

## The cheapest nonzero translation has a closed price

Let h=(m−1)/2. The weighted cut of a singleton has weight

    D=2 Σ_{j=1}^h (4^j−1).

This is the smallest nonempty proper cut weight. To prove it, the largest-cost edges are the exponent neighbor cycle (gap m−1 even), each of weight W=4^h−1. A cut crossing that cycle at least four times already weighs at least 4W>D. Otherwise the cut crosses it twice and is a single proper cyclic interval. Such an interval is not invariant under any nonzero shift (its indicator has a unique entrance around the cycle), so it crosses at least two edges of each undirected jump size. Adding their costs gives ≥D. Thus the cheapest nonzero translation costs exactly D, and every translation by a single named step, or its negative, attains D. For m=5,7,9 this gives 36,162,672.

These are paths of physical adjacent trades on maximum progression packings. A direct simultaneous replacement can be much cheaper and is a different metric.

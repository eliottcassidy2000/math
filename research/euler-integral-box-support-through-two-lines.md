# Exactly what comes after the first joint discrepancy in the integral box

Extend [the first-joint-weight theorem](https://github.com/eliottcassidy2000/math/blob/f5df8d1771f9bc65f56b99449437749caa49e192/research/hadamard-bsd-integral-box-rigidity-first-two-weights.md). On r equal shores of size n≥5, over any abelian group, every nonzero full-box word of weight at most 2n is a sum of at most two constant marked axis lines. In particular:
- at weight 2n−2, the two lines intersect and their marks cancel;
- at weight 2n−1, the two lines intersect and their marks **do not** cancel;
- at weight 2n, the two lines are **disjoint** (parallel or not).
Here the full-box constraint means every alternating 2×⋯×2 sum vanishes, as in [the integral box decoder](https://github.com/eliottcassidy2000/math/blob/e244be39194777aa5b37998eeb1b81ba4d47b55d/research/euler-octahedral-integral-gluing-higher-shores.md). These are exact Hamming supports; no magnitude or BSD height claim is made.

## Slice proof

Induct on the number of axes; a one-axis array must be constant. Slice in any coordinate. Differences of two slices satisfy the lower-dimensional box constraint.

If any slice vanishes, all other slices are themselves lower-dimensional box words. At most two can be nonzero by the n lower bound. With two, each is a single constant line of weight n. With one, the induction hypothesis applies.

Otherwise all n slices are nonempty. If their minimum support is at least two, equal total budget forces every slice to have support two. Differences have weight at most four, less than n, hence all slices coincide. Their two positions extend to two parallel lines.

In the remaining case choose a singleton slice. Each slice distinct from it has weight at least n−1 (its difference has weight at least n). Two exceptional slices would force total weight ≥3n−4>2n. So at most one slice differs from the singleton. Its weight is at most n+1, and the difference from the singleton has weight at most n+2<2n−2 since n≥5. By the first-joint-weight theorem the difference is a single constant lower-dimensional line. The common singleton extends to a line in the slicing direction, while that lower-dimensional correction is a line in the exceptional slice. This yields the asserted classification, and the intersection rules follow by counting their union. Distinct support lines are uniquely recoverable: any other coordinate line meets the true pair in at most two sites, while each true line still contains at least n−1 occupied sites.

## Finite coefficient counts

For a coefficient group of size q, put L=r n^(r−1) for the number of lines and I=binom(r,2)n^r for the number of intersecting unordered pairs of distinct lines (their point of intersection is unique). The counts at 2n−2, 2n−1, and 2n are respectively
```
(q−1) I,
(q−1)(q−2) I,
(q−1)^2 [binom(L,2)−I].
```
In particular the binary register has a true hole at 2n−1, while an integral register modulo p^l distinguishes cancellation and noncancellation at the very next weight. The calculation explains exactly which new marked interaction a binary-only quotient loses.

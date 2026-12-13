# Fractional ownership and local tail budgets for delayed congruences

The [one-end gcd charging theorem](https://github.com/eliottcassidy2000/math/blob/8831b1a40bea324b69888af4d3b53fa91e48670c/05-knowledge/results/erdos25_oriented_compatible_gcd_faces_20261213.md) bounds the number of gcd labels a progression must own. Its second moment also accepts fractional ownership and a different optimizer in each surviving prefix class. This is another sufficient condition, not a solution to unrestricted Erdős #25.

## The exact finite fractional budget

On the finite compatible graph used for one tail estimate, give variables x_(i,d)≥0 to incident labels. Require x_(i,d)+x_(j,d)≥1 on each compatible pair ij of label d. Minimize B subject to Σ_d x_(i,d)≤B at every vertex i. There is no requirement that the assignment be chosen consistently on different cutoff graphs or prefix classes. Equivalently,
```
 B = max_(nonnegative edge vector w) [Σ_e w_e / Σ_i max_d Σ_(e incident to i with label d) w_e].
```
Ignore the all-zero vector and use B=0 for an edgeless graph. This is linear programming duality: normalize the sum of the row multipliers to one and put edge multipliers w on the pair constraints. The incident mass at each individual label is bounded by the row multiplier. Conversely, for an edge vector w the cheapest possible row multipliers are those maxima. Thresholding x at 1/2 gives an integral orientation budget at most 2B; a compatible graph with all edges carrying one label already has fractional budget 1/2 and integral budget 1.

## Why the exact fractional number enters the density bound

With the original notation for disjoint assigned-integer masses c_i, the off-diagonal term in the conditional Haar second moment can be charged by
```
Σ_(i<j) d_ij c_i c_j
 ≤ Σ_i c_i Σ_d x_(i,d) d Σ_(j: label ij=d) c_j .
```
All the integers assigned to targets in the innermost sum are distinct and lie in the same conditional class modulo d. Thus the same progression bound applies to their sum regardless of whether any target also pays. With the original diagonal estimate this gives (1+2B)(1+P/H_X) times the conditional Haar tail mass on a surviving class mod P, at harmonic cutoff X.

In particular write β_z for the Haar mass of the full tail union conditional on a surviving prefix class z, and let B_z bound the fractional budget on its projected finite graphs uniformly in cutoff. It is sufficient that along an exhausting sequence of prefixes
```
 (1/P) Σ_(surviving z) (1+2B_z) β_z  → 0.
```
The proof keeps each prefix fixed before taking the cutoff to infinity; the terminal factor 1+P/H_X tends to one, and the finite prefix activation delay is irrelevant in the limit. This allows very large budgets on rare surviving classes and discards all classes already rejected by the prefix. In the sparse-modulus case the same conclusion holds for natural density using the original deletion of moduli above X/ρ_X and the factor 1+P/ρ_X. One can take different fractional covers at each cutoff because the estimate is pointwise in that finite graph.

This formulation links the marked orientation to a dual obstruction: the budgets are high exactly when compatible edge mass can be spread across many labels without being concentrated on any one label at each receiving progression. What is missing in unrestricted #25 is a bound for those optimized conditional budgets (or another control of the actual conditional tail mass).

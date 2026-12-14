# Strongly polynomial Hall decoding on incidence forests of any arity

The [arbitrary-arity incidence-forest trial](https://github.com/eliottcassidy2000/math/blob/fc3ada48b3777ffa3d0cfc4f14e60806fee18078/research/erdos600_hall_incidence_forest_unbounded_row_arity_20261214.md) and the [all-price parallel-bundle decoder](https://github.com/eliottcassidy2000/math/blob/ad5f4ce6c431549eda97b009951d4a2e54f0e22b/research/erdos600_hall_forest_strongly_polynomial_price_profiles.md) fit together. The exact leakage and a minimizing input are computable in O(N² log N) rational operations, where N counts parents, physical incidences and factor nodes. The count is independent of coefficient bit lengths. More generally one may group arbitrary parallel **two-parent** rows into one bundle factor; require the incidence graph of these bundle factors and the remaining single physical rows to be a forest. Large factor arity is permitted on the single-row factors.

## Carry the entire finite price domain at every factor

At a parent v, the unit-value price is d_v−λm_v plus all child factor messages, with m_v>0. On its finite interval starting at zero, it is strictly decreasing, continuous, concave and piecewise affine. An ordinary two-parent bundle composes the fixed scalar lower envelope from the earlier decoder.

At a single physical row with parent coefficient a and children coefficients b_i, let ρ_i(λ) be the child prices divided by |b_i|. Restrict first to the common interval on which all child messages are finite. The row trial proof states that the row remains finite exactly when
```
ρ_i ≥ −1 for every i,      ρ_i+ρ_j ≥ 0 for every distinct i,j.
```
When valid, the unit-price function sent to its parent is
```
|a| min(1, ρ_1,…,ρ_d).
```
An empty child list yields |a|. These statements include equality; if a condition crosses below its bound, the corresponding single-branch or cancelling two-branch direction is negative with parent zero.

Every ρ_i is strictly decreasing, so every pair sum is strictly decreasing. Find the earliest boundary by scanning the merged pieces of each pair (and each individual function) for its first root. For the finite outgoing function, use the fact that a concave piecewise-affine function on an interval is the lower envelope of its supporting affine pieces. Concatenate the supporting lines of the truncated child functions and the constant line 1, take their lower envelope, and multiply by |a|. There is no multiplicative growth of price pieces, even though the identity of the cheapest child may switch many times.

## Global piece and operation bounds

Measure the number of breakpoints as the piece count minus one. A parent sum has no more breakpoints than the sum of its children's counts. A bundle adds at most its number of physical rows, by the monotone-composition proof. A single row with d children adds at most d beyond the sum of their breakpoint counts: its lower envelope sees at most one plus the sum of the child piece counts. Thus each subtree profile has O(its physical incidences plus its factors) entries.

At a row the total cost of all pair scans is O(d times the sum of the child piece counts), since a child list is used in at most d−1 pairs. The sum of child piece counts is O(N) at every row, and the sum of d over rows is O(N). All pair scans therefore cost O(N²) together. Direct slope sorting for the lower envelopes, parent-list merging, and bundle operations cost O(N² log N) altogether. Every coefficient is the cost or mass of a real anchored tree assignment on an affine piece; the assignments rescale by original row ratios along factor paths, so the rational bits of those coefficients and of their intersections are polynomially bounded.

At a component root the first boundary is either a root unit cost reaching zero or a descendant cutoff. The root-zero case uses a unit input at the root and follows stored minimizing choices. A cutoff at ρ_i=−1 sets one child scaled incidence to 1 with its parent zero; a cutoff at ρ_i+ρ_j=0 uses two cancelling incidences +1 and −1. Extend the stored child inputs by those scales and put zero outside. A tight bundle cutoff uses the ordinary one-parent witness. The resulting vector is nonzero with trial cost zero, while prices above the threshold have negative cost and prices below it do not. Taking the least component threshold gives the exact ratio and a witness, without any bisection.

For a three-parent row with coefficients all one, unit source masses, and child leaf tolls 0 and 1/2, the two child prices are −λ and 1/2−λ. Neither reaches −1 first, but their sum reaches zero at λ=1/4. If the root unary is 2, this is the first failure; the optimal vector has root zero and cancelling child values ±1, and indeed has ratio 1/4. The two-branch cutoff is essential even with all gains equal.

The [Kummer overlap archive](https://github.com/eliottcassidy2000/math/blob/f14076d184e6ffa0c631aa4c773aacae4a7ff978/05-knowledge/results/absolute_shtuka_kummer_torsor_overlap_20261209.md) is an analogy for the one joint row equation, not an absolute-shtuka construction. The [articulation scalar atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/502fc2febd1992ee0451a7c03499dc52e042de15/abstract-concepts/hall-articulation-scalar-positive-folding-bipartite-blocks.md) supplies the actual one-coordinate interface, and [all-price forest curves](https://github.com/eliottcassidy2000/abstract-structures/blob/4a00678a08d3c469e435b50ac26b51d9c7cd17c5/abstract-concepts/hall-forest-all-price-curves-monotone-crossings.md) distinguish an additive piece count from an alphabet explosion. The result is about compact Hall leakage, not fixed-order Erdős #600.

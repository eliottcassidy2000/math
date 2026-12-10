# Two saturated directions: all minimum-mass arrays and their labeled count

Let n≥3 and let X be a finite array over F_p, balanced in the sense that every coordinate line sums to zero. The mass is the sum of the least nonnegative representatives of its entries. Prescribe L occupied labels on each of the first two coordinate axes, and ℓ_i occupied labels on axis i≥3, with 2≤ℓ_i≤L. Here all occupied label sets are fixed and labeled.

**Cycle normal form.** At the leading-axis lower bound Lp·2^(n−2), every array is a disjoint union of simple bipartite cycles on the first two label sets. Each cycle carries an alternating coefficient with one free nonzero scalar, and one two-point difference in each other direction. Those trailing pairs are constant along the cycle but may repeat between cycles. This is an exact classification, not just a construction. It complements the [three-level mass and equality bound](https://github.com/eliottcassidy2000/math/commit/ea49374763ce7fa84f3513a5fbf2ae0a0f11f8e1).

## Why the cycles are forced

A nonzero balanced d-dimensional slice has mass at least p·2^(d−1), by slicing inductively down to a balanced line. Equality at d=1 means two opposite entries. At d≥2, equality in each slicing direction leaves exactly two occupied levels on each axis, and balance forces the associated alternating box with a nonzero coefficient.

Apply this to the L slices in the first direction. At the lower bound each slice is a binary box and projects to exactly two labels of the second direction. Every second-direction label must occur in at least two slices: with only one, a nonzero entry could not cancel along the first direction. There are exactly 2L incidences and L labels, so each label occurs precisely twice. The projected support in the first two coordinates is therefore a simple 2-regular bipartite graph, hence a union of alternating cycles, each using k≥2 labels on each side.

At a second-axis label its two incident restrictions must be negatives of one another. Their trailing supports, products of two-point sets, must therefore agree. At a first-axis label its two restrictions also have identical trailing supports. Propagating along a cycle shows that all pairs in directions 3 through n are constant along that cycle. Fix an order on each trailing label set, so each factor is canonically oriented. Their product makes the remaining edge coefficients alternate; a connected cycle has one independent nonzero scalar (including in characteristic two). Conversely these choices give balanced arrays of precisely the lower-bound mass. Distinct cycles cannot overlap in the first two directions, so sharing a trailing label introduces no hidden compatibility constraint.

## Labeled census and existence criterion

Write a_k for the number of cycles using k labels on each side, with ∑_{k≥2} k a_k=L and c=∑a_k. For ℓ,c≥1 define
`T(ℓ,c)=Σ_{j=0}^{ℓ} (−1)^j binom(ℓ,j) binom(ℓ−j,2)^c`.
This counts assignments of a pair to each of c distinguished cycles whose union is the entire prescribed ℓ-label set, by inclusion-exclusion.

For fixed cycle type (a_k), the exact number of arrays is
`(L!)² · [∏_{k≥2} 1/((2k)^(a_k) a_k!)] · (p−1)^c · ∏_{i=3}^n T(ℓ_i,c).`
To see the bipartite graph factor, order left and right vertex labels separately, split them into ordered component blocks of their prescribed sizes and read alternating cycles. Rotating the k left starting vertices or reversing the orientation gives 2k representations per cycle, including a four-cycle (k=2); also divide by permutations of same-sized components. The graph determines its components without a labeling order, so the pair assignments and scalar choices then count independently on its distinct components.

Sum over the finitely many cycle types to count the full equality fiber. The bound is attained **if and only if every ℓ_i≤2 floor(L/2)**. Necessity is immediate from c≤floor(L/2). For sufficiency use only four-cycles if L is even, or one six-cycle and otherwise four-cycles if L is odd; then c=floor(L/2). Every ℓ from 2 through 2c can be covered by c two-element subsets (use disjoint pairs, letting an odd leftover share a previously used label, then repeat a pair as necessary). Thus at odd L a third tied maximum rules out equality, while all smaller counts are allowed. At even L, any third tied axis forces exclusively four-cycles and disjoint pairs on every tied axis.

For example n=3 and counts (5,5,4) force the type 2+3, giving 600 bipartite graphs and six assignments of two complementary trailing pairs, hence exactly 3600(p−1)² labeled arrays. As an independent small check, enumerating unions of two disjoint matchings and deduplicating gives graph counts 1 (L=2), 6 (L=3), 72+18 (L=4, types 4 and 2+2), and 1440+600 (L=5, types 5 and 2+3).

The result is for balanced arrays, before any further Frobenius orbit or ghost-readout constraints. In particular, it does not turn every counted cycle into a rational packet.

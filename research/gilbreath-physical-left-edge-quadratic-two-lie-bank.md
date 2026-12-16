# Two wrong physical reports via the cold left edge

The [row-zero/front-only menu](https://github.com/eliottcassidy2000/math/blob/66409f68e01799fb86099274b5f88ae880e75515/research/gilbreath-one-past-dyadic-physical-handoff-sharp-taps.md) cannot correct two wrong reports: changing the final spend changes only three reports, including its spend read. In the same cold collar, allowing smaller-depth **actual cells on the cold left edge** removes the obstruction. This is a different predicate from the [two terminal seed bits](https://github.com/eliottcassidy2000/math/blob/2a1fedf9978d1af5b4d37ce874cb4f7a5eab6696/research/fermat-gilbreath-eight-adaptive-literal-cells-all-dyadic-widths.md).

Let n=2^d, d≥3. For each depth m<n, let L_m be the parity of the half-height at spatial position 1, in the untouched cold cone. Beside the n spend bits y and the row-zero cells z, this gives the dual subcube chart

    L_m = XOR_(k⊆m) z_(n−1−k) = XOR_(i⊇m) y_i.

The first equality is Pascal on the cold cone. In the second, the coefficient on y_i counts k⊆m disjoint from i, thus 2^|m backslash i| even unless m⊆i. The two charts supply positive and negative bit tests and the associated quadratics as physically distinct readings. L_(n−1) would duplicate an actual spend cell and is not used.

Read two copies of the whole parity through L_0=z_(n−1) and final front H_n minus the trusted h. For each address bit, read both the all-ones half-cube test from L and the all-zeros half-cube test from z. Read every upper pair-of-bits test from L, and read the lower pair-of-bits tests for the edges of any edge cover of the d address coordinates in the complete graph. Take an edge cover of size ceil(d/2). None of these tests uses a previously read cell: among the checked left-edge depths all have bit weight ≤2, while the spend cell on that edge has depth n−1; the only initial spend cell is z_0 and all chosen lower addresses are nonzero.

The resulting systematic binary report code has distance at least five:

1. One changed spend gives both totals and one response for each address bit pair.
2. Two different addresses produce two changes per differing bit. If they differ in exactly one bit, a positive quadratic involving this bit and a shared 1 detects them. If they share no 1, an incident edge of the lower quadratic cover uses a shared 0 and again distinguishes them.
3. Three changed spends change both totals.
4. Four changed spends with nonzero address XOR change a linear test. If their address XOR is zero, they form an affine 2-plane with linearly independent directions. Some two coordinate positions give an invertible projection on those directions, so the upper quadratic on those positions is one at exactly one of the four addresses.
5. Five or more changes are already sufficient on the systematic reads.

Thus **2+2d+binom(d,2)+ceil(d/2)** extra single-cell parity taps suffice to recover the spend word with two wrong reports, or any mix with 2e+s≤4. This is an upper bound, not a claim of optimality. At width 8 this gives 13 extras. The geometric distinction from the one-error [dual endpoint bank](https://github.com/eliottcassidy2000/math/blob/70bfdcac6eff440096524c647d9875a3b2d08307/research/gilbreath-dyadic-handoff-physical-dual-endpoint-bank.md) is that two errors force one to separate address parallelograms, for which lines alone supply no witness.

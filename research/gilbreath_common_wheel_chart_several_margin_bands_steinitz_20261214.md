# One proximity chart preserves several wheel-margin bands

The [single-exact-margin chart](https://github.com/eliottcassidy2000/math/blob/edc85abb05417cdfddf3c047912bfd3595a4131f/research/gilbreath_unknown_wheel_phases_common_proximity_chart_crossing_spans_20261214.md) removes cancelling integer cut steps. This extends it to a fixed number of **simultaneous exact quotas, intervals, or one-sided margins**. The extra datum is directional slack at each margin, not a separate independently rounded witness.

## Statement

Let r+1 prefix potentials obey integral difference bounds, with x_0=0. Impose d rows A x in a product of closed intervals, allowing exact equalities and infinite endpoints. Assume all A coefficients are integral and add the compensating coefficient at x_0 if necessary so each row sums to zero. Set D=max(1, maximum positive coefficient mass in any row), and fix a common wheel modulus W. For **any** real feasible center x*, every residue fiber modulo W with an integral feasible point has one y in the common chart

    ||y−x*||∞ <= W [ r + (r+2)((2dD+1)^d−1) ].

The chart does not depend on physical radius, gap sizes or sizes of the quotas. Difference constraints may cross. This is a feasibility theorem with a supplied set of d margin intervals, not a rounding of every relaxed point into every phase.

## Cut charges and slack charges

Choose a feasible integral y of the given phase minimizing total absolute distance to x*. A closest point exists for a nonempty integral fiber, even if the difference system is not bounded. Decompose y−x* into the gaps between sorted heights above and below zero, using at most r signed indicator cuts eta_j. Write each positive gap as g_j=W h_j+e_j, with integer h_j>=0 and 0<=e_j<W. Removing any subcollection of its full W-steps preserves all residues and all difference constraints: the height order is unchanged, and each directed difference moves between its old value and the center's value, never outside. If a real cut is removed, distance strictly decreases.

A full cut has vector charge A eta_j in [-D,D]^d. Set s=A(y−x*)/W. For each row i add floor(|s_i|) **slack-only** unit vectors −sign(s_i) e_i, with e_i here the standard coordinate vector. Selecting slack does not move any potential; it only certifies how much of that row's charged displacement may be removed. If a nonempty submultiset of the real and slack unit charges summed to zero, it must contain a real cut: slack vectors alone point in only one direction in each coordinate. The removed real charge in row i then has sign s_i and magnitude at most floor(|s_i|). Thus the actual margin moves only toward the center's margin and never past it. Every band survives, and distance strictly decreases. Consequently the real-plus-slack multiset contains **no nonempty zero-sum submultiset**.

Its total has infinity norm at most rD+1, since it differs from zero only by the fractional cut remainders and the fractional slack remainders. Add at most r+1 integer auxiliary vectors, each bounded in infinity norm by D, whose sum balances this total. This is possible by splitting each integer coordinate separately into chunks of size at most D and packing corresponding chunks into the same vector slots. They are balancing devices, not permitted removals.

## Counting with Steinitz

The [Steinitz rearrangement lemma, in the form used by Eisenbrand and Weismantel](https://arxiv.org/abs/1707.00481), orders the resulting zero-sum vectors so that all partial sums lie in the integer cube [-dD,dD]^d. There are (2dD+1)^d possible partial sums. The at most r+1 auxiliary vectors break the order into at most r+2 blocks of real-plus-slack vectors. No block can have more than (2dD+1)^d−1 entries, since a repeated sum inside one block would be a permitted zero-sum removal. In particular the number of **real** full W-steps is at most (r+2)((2dD+1)^d−1). Add the at most r fractional cut gaps to obtain the claimed chart radius. For one exact row the specialized one-dimensional argument gives a tighter bound.

## Bounded-width phase search

A single relaxed LP with the margin bands gives a common center, or proves impossibility. For a bounded-treewidth difference graph, restrict every vertex to integral values within the chart, enforcing its wheel residues locally. Along a tree decomposition keep the d additive margin registers, counting each vertex once. Subtract floor(x*_i) in the registers: each has magnitude O(D times the chart radius), so the state range depends on W,r,d,D, not on the numerical gaps or targets. For fixed width and fixed d this yields polynomial work in the numerical W and D. Enumerate shared missed-residue tuples outside; do not split the exact witness by row. This does not contradict [the arbitrary-width two-margin hardness result](https://github.com/eliottcassidy2000/math/blob/2a40f0e36bf957ee6f72239e9d76f138a162f806/research/gilbreath_fixed_chart_rounding_ideals_two_margin_hardness_20261214.md); the bounded chart alone does not make general graph gluing polynomial.

Atlas moves: [marked lattices](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-integral-lattice) retain exact residues while shrinking cuts; [closest fiber sections](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fixed-fiber-ledger) use one common relaxed center for every candidate fiber; [missed interactions](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/hidden-mixed-direction) require one common zero-sum removal across rows. The theorem is wheel admissibility, not a prime realization theorem or an all-depth wall bound.

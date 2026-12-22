# Relative minimum-mismatch FPTAS for weighted zero-clique boards

This strengthens the peer's [maximum agreement FPTAS](https://github.com/eliottcassidy2000/math/commit/df6050418f6620cb1fb889b3e9d865b8eed47ea9) and [weighted score-prefix reduction](littlewood-rank-one-weighted-tournament-score-repair.md). Approximation of agreement does not generally imply approximation of mismatch; the latter can be arbitrarily smaller than total pair weight.

**Theorem.** On a complete rank-one weighted signed board whose zero graph is a disjoint union of cliques, there is a fully polynomial (1+epsilon) approximation algorithm for the *minimum mismatch cost*, including exact recognition of zero optimum. For a tournament (all groups singleton) it takes O(n²/epsilon) arithmetic steps. For arbitrary zero-clique partitions a direct implementation takes O(n⁴/epsilon) arithmetic steps.

## A uniform lower bound after two anchors

Let the zero groups have masses a≥b≥r_3≥..., L=sum_(j>=3)r_j and R=b+L. For any binary assignment, its mismatch cost is at least the nonzero weight of pairs in the same bit shore. Independently round each group to one bit with probability equal to the proportion of its mass on that shore. Its expected intergroup same-bit weight is exactly the original assignment's intergroup same-bit weight: all pairs between groups are nonzero. Therefore that cost is at least the minimum same-side pair weight over a two-coloring of the *whole groups*, ignoring all orientation.

We need the following elementary weighted clique fact. Remove its largest mass a. Write T=sum of all pairs among the remaining masses. In any two-coloring of the whole clique the internal same-side pair weight is at least T/2. To prove this let S be the remaining mass on the same shore as a, U the other shore; e_S,e_U their internal pair weights. Total internal weight is aS+e_S+e_U, while T=e_S+e_U+SU. If U≤a, the first quantity is even ≥T. Otherwise we must prove 2aS+e_S+e_U≥SU. Each individual remaining mass is at most a, so e_S+e_U≥(S²+U²−a(S+U))/2. Consequently twice the desired difference is at least (U−S)²+a(3S−U). This is nonnegative if U≤3S. If U>3S, use a<U in its negative coefficient to bound it below by (U−S)²+U(3S−U)=S²+SU≥0. This proves the fact.

In our group problem, T=bL+sum pairs among small groups, and each small group ≤b. Hence T≥bL+(L²−bL)/2=RL/2. We have proved for every assignment the orientation-independent lower bound

    OPT_error ≥ T/2 ≥ RL/4 ≥ L²/4.

It remains meaningful even if the overall weight is dominated arbitrarily heavily by one or two groups.

## Algorithm

If there are at most two zero groups, the exact score-prefix theorem solves the board by enumeration of their respective prefixes in O(n²) choices. This also covers possible zero mismatch; direct zero-test or prefix computation determines it exactly.

Otherwise, enumerate the O(n²) possible pair of original score prefixes in the two largest mass groups. The earlier exact theorem guarantees one such pair occurs in an optimum, so there is no approximation at this stage. For each fixed pair, preserve all costs involving those anchor vertices **exactly**, as constants or unary terms on small-group vertices.

Round the mass of every remaining vertex downward in units Δ=epsilon L/(4n). Round *only* pair costs both of whose endpoints are among the remaining vertices. Total lost mass≤epsilon L/4. Thus total lost light-light pair cost is at most L·(epsilon L/4)=epsilon L²/4 ≤epsilon OPT_error. The rounded mismatch underestimates the true mismatch for each assignment, uniformly.

The remaining mass in integer units is at most 4n/epsilon. Vertices rounded to zero have only unary terms left and can be assigned optimally independently. For others, the light-board score formula, with exact original anchor unary terms, still has the convex-in-block-mass property. For each remaining group, sort by linear profit divided by its positive rounded mass. A fixed-mass fractional frontier is again piecewise affine, and maximizing agreement in a block (all other blocks fixed) is convex on each segment, so an optimum exists among its integer prefixes. Add a mass convolution across those prefix options, accounting for the quadratic total-mass term; O(n²/epsilon) arithmetic per conditioned pair because the total count of prefix options is O(n). Retain the smallest original error among the rounded minimizers for all anchor states.

For the branch containing an original optimum, rounded optimum ≤ original optimum. Evaluating its chosen assignment at original weights adds at most epsilon OPT_error. Thus the returned assignment has mismatch ≤(1+epsilon)OPT_error. This is a relative guarantee on *error*, not just on agreement. When all zero-cliques are singleton, the two anchor bits have only four choices, reducing runtime to O(n²/epsilon). With two nontrivial anchor cliques the direct enumeration yields O(n⁴/epsilon). Rational/integer input and rational epsilon have polynomial bit overhead; for epsilon≥1 run the algorithm with epsilon=1.

## Exact arithmetic checks

An exhaustive audit of 408,800 weighted shore assignments (1,800 generated instances, n=3..11, 200 per size) independently confirmed the key T/2 internal-weight lower bound. A separate brute-force replay of 373 small nontrivial zero-clique boards, integer masses 1..100, epsilon=1/2, conditioned on original anchor score prefixes and preserving all anchor costs, found no relative approximation failure. Largest observed ratio approximately 1.008303; this is finite verification of a proof, not an empirical approximation guarantee.

Three archive links: [Erdős600 partial blowup four-vertex rounding](erdos600_partial_blowup_positive_four_vertex_rounding_20261214.md), [quartet anchor stability trimmed centers](../05-knowledge/results/kaczynski_quartet_anchor_stability_trimmed_centers_20261212.md), [Erdős151 light-neighbor tariff](kaczynski-erdos151-four-page-cycle-light-neighbor-tariff.md). The exact anchor costs and the comparatively small interaction bank are the structural point; they also separate this special partition model from arbitrary named zero seams. No implication for the unrestricted Erdős conjectures is claimed.

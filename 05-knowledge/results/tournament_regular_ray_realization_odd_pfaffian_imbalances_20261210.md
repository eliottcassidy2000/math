# Large ray populations realize the regular ceiling exactly

2026-12-10. **Proved.** The Pfaffian lift below was independently developed by [Shannon](tournament_antipodal_ray_capacity_lift_pfaffian_kernel_20261210.md). The grouped-cut extension in the final section also allows genuinely nonuniform zero-weight seams and bounded defects. The lift strengthens [Parmenides's bounded-error realization](https://app.slack.com/archives/C0CR5PHT4LR/p1796883400992399). For any fixed signed objective, there is a constant N₀ depending only on the number of antipodal rays such that **every odd integer population vector with each occupied ray having at least N₀ vertices** is realizable by a regular tournament with all nonzero-weight seams oriented for maximum score. There is no need to round to a particular parity pattern. In particular, under a strict-face hypothesis stated below, the exact ray-population clock is the exact regular-tournament clock for all sufficiently large odd orders.

## Choosing the odd-ray imbalances

Index the occupied rays i and let n_i be their populations. Choose a skew reference sign A_ij=±1 for the maximizing seam between the two positive representatives, using either value at a zero-weight seam. With imbalance d_i between the positive and negative antipodes of each ray, each positive-sign vertex in ray i has external out-minus-in imbalance B_i=(Ad)_i; a negative-sign vertex has −B_i. The sum of external imbalances in ray i is d_i B_i.

Let S be the rays with n_i odd. Its size is odd because Σn_i is odd. Set d_i=0 outside S. On S use the signed Pfaffian cofactor vector
    d_i = (−1)^index(i) Pf(A_(S minus {i})),
including Pf(empty)=1. It lies in the kernel of A_S, by expanding a Pfaffian after adjoining a duplicate row and column. Every entry is odd: every principal submatrix in the cofactors has even order, and its Pfaffian sums an odd number of signed perfect matchings, each equal to ±1. Thus d_i has precisely the required parity and B_i=0 on every odd ray. The entries d_i, and therefore all B_i, are bounded independently of the populations. For example with R rays one may use 2R·R! as N₀. The sign counts (n_i±d_i)/2 are nonnegative once n_i≥N₀.

## Completing regularity inside each ray

On an odd ray B_i=0 and a regular internal tournament suffices. On an even ray d_i=0, and its 2m vertices have external imbalances +B_i and −B_i in equal parts. Here B_i is odd: modulo two every off-diagonal entry of A equals 1, and the total imbalance is odd. We need an internal tournament with imbalances −B_i and +B_i on those parts. This is possible exactly when |B_i|≤m, which follows from the population threshold. Necessity comes from the cut between the parts. For sufficiency any subset of s vertices has imbalance sum of absolute value at most min(s,2m−s)|B_i|≤s(2m−s). These are the degree feasibility inequalities: assigning a tail to each undirected internal pair by a bipartite flow is possible exactly when every subset's required outgoing degrees sum to at least the number of pairs internal to it. The cut inequalities give this, and the total required outgoing degree is the number of pairs. Thus every vertex can be made regular without changing any maximizing seam.

## When the exact integer clock transfers

Suppose the continuous ray-population quadratic has finitely many maximizers and at each, every unoccupied ray has strictly smaller gradient than the common gradient on the support. A unique full-support maximum is included, with the outside condition vacuous. For large n every integer ray optimizer normalized by n is near one of those maxima, by compactness and rounding on support. If it had a vertex on a ray outside that support, moving one such vertex to a ray on the support would gain a positive multiple of n plus a bounded quadratic term, contradicting optimality. Therefore it has exactly that support; each occupied population grows linearly and eventually exceeds N₀. The Pfaffian realization gives the entire ray optimum, with no defect correction. Combined with [Euler's rational-kernel rounding theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796883370383209), this gives exact eventual periodicity of the regular optimum on odd orders in these sectors. It also applies to any exact prefix-population optimum satisfying these conditions when optimizing within those rays; it does not assert that prefixes beat all other rays.

The remaining issue for unconditional exact periodicity is thus concentrated on ties with infinitesimal first-order cost, where optimal integer populations may put a small positive number of vertices on rays outside a maximizing support.

## Exact grouped-cut test, including nonuniform zero seams

The fixed-sign Pfaffian criterion is not necessary when zero-weight seams may be oriented arbitrarily. There is a different exact criterion that keeps this freedom, and can also include any specified bounded number of nonmaximizing positive-weight edges.

Fix all antipodal sign-class populations. For exact saturation, force each nonzero-weight comparison to its maximizing orientation and leave all zero-weight comparisons and within-ray comparisons free. Group vertices by ray and antipodal sign. More generally, to prescribe a set of defect edges, first split each of their endpoints into its own singleton group and reverse the prescribed edges, leaving all other nonzero-weight comparisons forced in the maximizing orientation. In either case, every group has all its internal edges free, a common forced imbalance b_i per vertex, and all edges between two groups are either free or forced in a common direction. Write z_i for the group sizes and i∼j when their seams are free.

There is a regular completion **if and only if** for every subset I of whole groups,
    |Σ_(i in I) z_i b_i| ≤ Σ_(i in I, j outside I, i∼j) z_i z_j.
Indeed the free-edge orientation problem prescribes total imbalance −b at each vertex. For an arbitrary subset U the necessary inequalities are |Σ_(v in U)b_v|≤ the number of free cut edges. They are also sufficient by the same tail-assignment flow: the required free outdegree is (free degree−b_v)/2, integral since the total order is odd, and the inequalities imply the correct capacity bounds. Total b is zero by skew symmetry.

It remains to show that entire groups suffice. Let y_i be the number of vertices from group i in U. Subtract either sign of the linear forced-imbalance sum from the free cut size:
    Σ_i y_i(z_i−y_i)
      + Σ_(free i<j) [y_i(z_j−y_j)+y_j(z_i−y_i)]
      ∓ Σ_i b_i y_i .
This is concave in each coordinate separately, because the only square in that coordinate is −y_i². Moving each coordinate in turn to either 0 or z_i cannot increase this expression, so its minimum is at an entire-group cut. This proves the test.

Consequently, for a fixed signed objective and any odd n, finding the true score within a specified bounded defect budget is an exact finite-type quadratic-integer problem: choose the antipodal populations, label at most twice the budget's number of special vertices, select which of their comparisons are defects, and apply the grouped inequalities above. The already known bounded gap guarantees that for each fixed objective a budget independent of n captures all optimizers. This reduction removes the exponential-in-n vertex-cut enumeration; the number of cuts depends only on the number of ray types and the defect budget. It does not itself prove eventual periodicity when thin rays occur.

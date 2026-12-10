# An adaptive affine refresh breaks the Ferrers tail at constant mean cost

The [nonadaptive Ferrers design laws](shannon_ferrers_logarithmic_exact_design_and_fractional_matching_20261210.md) pick the refresh locations without seeing the tile. With adaptive location choice the budget scale changes. On a uniform marked even tile of size n=2m over F_Q, there is a refresh algorithm such that

    U' is exactly uniform,
    E[number of independently refreshed entries] ≤ 2/[Q(Q−1)²],
    |Corr(D_m(U),D_m(U'))| = O_Q(1/n).

The algorithm does not use the values of the entries it decides to refresh. Its charge is for the replacements, not for observing the other entries. This is an expected budget result, not a worst-case budget bound. It does not contradict any fixed-entry optimization.

## The adaptive heat bath on one wing

Write C for the m×m upper-right block across the middle. Never refresh C. Use the [marked Ferrers decomposition](slack_seminar_ferrers_histogram_inverse_moment_fluctuation_20261210.md)

    D_m = Σ X_i + Σ Y_i + (1−Q^h)/(Q−1),
    h=m−rank C,

where X_i on the left refers to the mark in the new row j=i+1, i=0,…,m−1, and write d=m−i. The old cut consists of the previous i rows restricted to columns j,…,2m. Given those rows, let R_i be its rank. X_i equals Q^(m−R_i) if the new row with fixed first coordinate 1 lies in its row span, zero otherwise. Its conditional mark probability is at most Q^(R_i−(2m−i)), and its conditional mean is at most Q^-d.

Process the left rows in ascending order, using their current previous rows. At row j, if the first i rows of C have full row rank, reserve all k=d−1 entries strictly to the right of j but still on the *left half* (columns j+1,…,m). Inspect the rest of the row. Refresh the reserved block by fresh independent uniform values iff some assignment to that block could give the mark. Otherwise leave it alone. If the central rectangular rank test fails, do not refresh this row.

When the rank test passes, the row span of the old cut intersects the reserved coordinate subspace trivially: no nonzero combination of earlier rows can vanish on the right half. Thus each admissible reserved affine cube has exactly one marking point. Conditional on the past and the exposed part of the row, the reserved values are fresh uniform; deciding whether the cube has a mark does not condition on those values. This heat bath preserves the conditional uniform row law, and therefore the algorithm preserves the law of the entire left tile given C. Its candidate probability conditional on the preceding rows is at most Q^k Q^-2d=Q^-d-1 (singleton marking probability multiplied by the number of assignments). The expected cost of this wing is ≤Σ_(d≥1)(d−1)Q^-d-1=1/[Q(Q−1)²]. Independently use the reflected algorithm on the right half. The central block is unchanged and the whole output is exactly uniform.

## Why it removes all but a bounded covariance

For two distinct left indices i,j, the mixed term E[X_i(U)X_j(U')] is at most Q^-d_i-d_j. When j is later, condition on the coupled past before its row; the new row remains uniform and the first factor is already determined. When i is later, expose the coupled past before its row and use the same bound on the original mark. Hence all off-diagonal terms contribute O_Q(1).

For a same-row term, first suppose the central rectangular test passes and no earlier left row was refreshed. The weights are Q^d on both sides. Conditional on an original mark, the algorithm refreshes the entire reserved cube and keeps the mark with probability Q^-k. This includes k=0, understood as no change. Since the conditional original mark probability is ≤Q^-2d, this part of E[X_i(U)X_i(U')] is at most Q^-(d−1).

If any earlier left row was refreshed and the central test passes, both weights are still Q^d. The event of an earlier refresh is measurable before inspecting this original row, so the same conditional original mark bound gives at most Pr(any earlier refresh) ≤Σ_(d'>d)Q^-d'-1=O_Q(Q^-d) for the diagonal contribution.

Finally, if the central test fails, write e for the deficiency of its i×m rectangle. For either marginal tile the conditional second moment of X_i is ≤Q^(i−R_i)≤Q^e. The rectangle's left-kernel count gives E(Q^e−1)=(Q^i−1)Q^-m≤Q^-d, hence E[Q^e 1_(e>0)]≪_Q Q^-d. Both tiles have the same central event and both marginals are uniform; Cauchy–Schwarz bounds their diagonal cross term by the same order. All same-row contributions are therefore summable. The right wing satisfies the reflected estimate.

To control the mixed wings, condition on h. Given h, the column and row spans of C are independent uniform subspaces. The left-wing marks and the entire left transformation use C only through its column span: whether a combination of preceding rows equals the new right-half row is determined by the linear relations among these row-coordinate restrictions to that span. The full-row-rank test has the same property. The reflection uses only the row span. The two inner tiles and the refresh randomness are independent, so the original left and the transformed right wing are independent given h, and vice versa. Conditional means of either wing sum are O_Q(Q^h) by the marked decomposition; they are unchanged by the conditional heat bath. The central term and its products with either wing are bounded in expectation by the same finite second moment of Q^h. Thus the second mixed moment and the covariance of D_m(U),D_m(U') are O_Q(1). Dividing by [the exact variance](shannon_ferrers_exact_variance_and_seam_agreement_covariance_20261210.md), which is asymptotic to n, proves the claim.

The mechanism is to spend on a rare *possibility* of a far mark, never on whether its current hidden value happens to realize it. That distinction simultaneously preserves the correct law and takes the rare large jumps out of the mixed variance.

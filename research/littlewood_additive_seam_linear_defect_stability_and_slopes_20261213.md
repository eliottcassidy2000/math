# Additive-seam stability throughout every fixed linear error window

Let q=2^r and M₀(q)=q(q/8−1)/2. **For every fixed C≥0 and all sufficiently large q, every covector board of cost at most M₀(q)+Cq can be made optimal by changing at most floor(8C/3) row covectors.** This goes beyond individual second, third and two-edit levels: a bounded linear excess cannot hide a collective, many-row deformation.

Consequently the finite accumulation points of (M−M₀(q))/q, over sequences of boards with q tending to infinity, are exactly
```
{ (3a+4b)/8 : a,b nonnegative integers }.
```
The integer-scale splits within a slope record interactions between the edited rows. This is distinct from determining every such split.

## Quantitative stability given one optimal half

Use the [rigid-half normalization](https://github.com/eliottcassidy2000/math/blob/94ea61d69056a21195ae0c7bdd45b4941b417a42/research/additive_seam_rigid_hyperplane_cross_cost.md) and [matched-phase construction](https://github.com/eliottcassidy2000/math/blob/51f459687497100d6280b0b008b1cc2cfeb4bbdc/research/littlewood_additive_seam_sharp_rigid_half_defect_gap_20261213.md). Write t=q/16 for the phase-fiber size of one half. Suppose one half is optimal and M≤M₀+St, with t>17S/6. The first-half free word is b; each opposite row in phase a has cross-error word b+δ_a+g_x, for an arbitrary affine word g_x, where δ_a is the indicator of the first-half phase a.

Let g_a be a nearest affine approximation to b+δ_a, and R_a its residual, of size d_a. The two half costs are each at least the half minimum, so Σd_a≤8t+S. For distinct phases, d_a+d_c≥2t because the distance of δ_a+δ_c to the affine code is 2t. If p=min d_a, summing the other seven distances gives 8t+S≥p+7(2t−p); hence p≥t−S/6. Dropping the other six terms gives d_a+d_c≤2t+2S. If g_a+g_c were nonconstant along a phase fiber, the word δ_a+δ_c+g_a+g_c would have weight 4t, contradicting this upper bound. All g_a therefore become phase-affine after subtracting a common affine offset, which is absorbed into b.

The intersection sum of the eight residuals is at most 7S/2: twice that sum is 7Σd_a−Σ_(a<c)|R_a△R_c|, and each pair distance is at least 2t. In each fiber, take the majority prediction among the eight phase-constant words δ_a+g_a, with either choice at a tie; call the resulting phase word b₀. If b differs from b₀ at a point, that point belongs to at least four residuals, contributing at least six to the intersection sum. Thus E=|b+b₀|≤7S/12.

Replacing b by b₀ changes total residual weight by at most 8E, so it is still less than 10t. If b₀ has odd phase weight, all eight new residuals have even phase weight and at most one is zero (two zeros would say δ_a+δ_c is affine on three bits). Their total would be at least 14t. Thus b₀ has even phase weight. The new residual weights are now odd multiples of t, and the total less than 10t forces all eight to equal t. These are the unique one-fiber residuals of the phase code; they are matched by one common phase translation. With b₀ and those affine words the board is a full optimum by the matched-phase construction.

In the actual b-word, exactly one of the eight residuals contains any given point before the E flips, so the eight minimum distances sum to exactly 8t+6E. The same affine choices remain uniquely best because t+E<2t and distinct affine words differ in at least 4t positions. An opposite row not using its best choice contributes at least 2t−2E additional cross errors. If there are j such rows, then
```
(2t−2E)j ≤ (S−6E)t,     hence E+j ≤ S/2.
```
The last inequality follows by multiplying through and using S≤4t. Change the normal covector component at those E first-half points and repair the j opposite rows. This proves a repair bound of S/2 row edits from a single rigid half.

More generally, if the given half can be repaired with k rows and M≤M₀+Cq, first make those changes, extending the changed covectors from the half to the full space. They add at most kq/2 errors because a nonzero row change toggles exactly q/2 incident comparisons. Apply the lemma with S=16C+8k. Whenever q/16>17S/6, the original board is therefore within k+S/2=5k+8C row edits of an optimum.

## Obtain an anchor by descending only a bounded number of times

The [third-level theorem](https://github.com/eliottcassidy2000/math/blob/1af52303d49a6197677ae9818b19c2d9c040ef3e/research/additive_seam_third_cost_one_row_annihilator_20261213.md) gives repair by at most one row through M₀+q/2 for q≥65,536 (including the optimum and the [second level](https://github.com/eliottcassidy2000/math/blob/f7dc376776b220795485682da840dddc973c0868/research/heraclitus_additive_seam_second_cost_mask_classification_20261213.md)). This is the anchor when C≤1/2.

When C>1/2, average the costs on all affine hyperplanes. The mean is M(q−2)/(4(q−1)), so there is a half of cost at most
```
M₀(q/2)+(C/2+7/32)(q/2).
```
In fact the bound from the mean is smaller by (C−7/16)q/(4(q−1)). The new normalized allowance C/2+7/32 tends under iteration to 7/16, below 1/2. After a number of cuts depending only on C the anchor applies, provided the original rank is sufficiently large. Now ascend the chosen chain, using the preceding quantitative lemma each time. The provisional number of row changes at each step is a constant depending only on C, and all the required inequalities on q/16 hold for large enough starting q.

Finally, if k actual distinct rows changed from an optimum, each adds at least 3q/8 when done alone; counting their shared pairs can save at most 2 per pair. Hence
```
M−M₀ ≥ 3kq/8 − k(k−1).
```
Since the provisional bound on k is constant, this excludes k>floor(8C/3) for all sufficiently large q. The proof works at the level of row covectors, not just comparison counts.

## Uniform version: windows that grow with the rank

The same proof yields a quantitative bound when C itself depends on q. For C>1/2 and q≥2²¹ C, the number of repairs needed is at most
```
floor(8C/3 + 24 C²/q).
```
Indeed, put C_i=7/16+(C−7/16)/2^i, q_i=q/2^i, and stop at the first d with C_d≤1/2. Then 2^d≤32C and q_i/C_i≥q/(15C) for all i≤d. In particular the smallest board has at least 65,536 rows. The anchor provides at most one edit, hence at most 3C_d. Induct upward: if the child needs at most 3C_(i+1) edits, then S≤28 C_i+21/4≤(77/2)C_i, and the one-half lemma bounds the provisional repair count by (31/2)C_i+105/32≤23C_i. The conditions on q_i guarantee t_i>17S/6 and 3q_i/8−23C_i≥q_i/3. The shared-edge lower bound therefore implies that the actual number of changes is at most 3C_i, completing the upward induction. At the root, insert k≤3C into k≤8C/3+(8/3)k(k−1)/q to obtain the claimed bound.

Thus the coefficient 8/3 is still asymptotically sharp for windows C=o(q), not just for fixed C. Density-scale windows are not addressed; even the explicit uniform hypothesis restricts C/q.

## Slopes and examples

An edit adds 3q/8 alone if it is nonzero on the common fiber direction and q/2 alone if it annihilates that direction. With a edits of the first type and b of the second, the combined cost satisfies
```
M−M₀ = (3a+4b)q/8 + O((a+b)²).
```
The error arises solely on comparisons internal to the edited row set. For bounded normalized excess the theorem bounds a+b independently of q, so any finite limit is one of the stated slopes. Conversely, for any fixed a,b choose that many distinct rows of a pullback optimum and make edits of the specified types; the required covectors exist at every sufficiently large rank, and the interaction term divided by q tends to zero. This proves the reverse inclusion. For example, there is no macroscopic slope 5/8 between the single transverse edit and the two cheaper edits, regardless of affine relabeling.

This is a stability theorem for the binary covector seam, not an unrestricted solution of a named Erdős prime or coloring problem.

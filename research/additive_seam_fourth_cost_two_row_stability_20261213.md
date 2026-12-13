# The fourth additive-seam cost is exactly M₀+3q/4−2

For every q=2^n≥131,072 the first four distinct unrestricted costs are
    M₀, M₀+3q/8, M₀+q/2, M₀+3q/4−2,
where M₀=8 binom(q/8,2). Every fourth-cost mask is a two-row edit of an optimal assignment: both changes restrict nontrivially to the common fiber, both toggle the edge between their two rows, and those rows began in different fibers.

The key is that a second-cost half can be repaired before applying an optimal-half stability lemma. This handles the branch where the five-clique estimate alone no longer forces an optimal half.

## An optimal half gives at most two changed rows through excess 13r−2

Write r=q/16. Use the [optimal-half cross affine code setup](https://github.com/eliottcassidy2000/math/blob/5a59a742298bdc03ce7888d834a73fc1b2881ead/research/additive_seam_optimal_half_sharp_next_gap_64_128_20261213.md). For each of eight phases choose a minimizing affine correction g_a for b+δ_a, with residual support R_a and weight d_a. By the cross budget, the even sum Σd_a is at most 8r+12. Each pair satisfies d_a+d_c≥2r, so d_a+d_c≤2r+12 too by pairing off the other six. The affine difference g_a+g_c must be constant on each fiber: otherwise its sum with the two indicator fibers has weight 4r, which is greater than 2r+12. Subtract a common affine offset from b.

Also the residuals overlap by at most six per pair, since their symmetric difference weighs at least 2r. On each fiber where b is nonconstant, a residual contains either one side or its complement. At most one residual contains the larger side, whose size is at least r/2>6. Every site on the smaller side is therefore in at least seven of the eight residuals. Summing overlaps gives an exact majority repair bound:
    21 · (# minority sites of b) ≤ Σ_(a<c) |R_a∩R_c|
       ≤ (7/2)(Σ d_a−8r) ≤ 42.
Thus b is a phase word b₀ changed at t≤2 points. The phase word must have even phase weight: otherwise the phase distances for b₀+δ_a are 0 or 2r in physical sites, and changing t points cannot give any weight near r. More explicitly each d_a is within 12 of r: d_min≥r−2 follows from Σd_a≥8r+6(r−d_min) if d_min≤r; then d_a≤r+14 by the pair bound, which suffices for r≥16.

For the even phase word b₀ there is the matched affine optimum, with the eight unique residual fibers permuted by translation. Changing at most two points cannot alter the best affine corrections: the unique old corrections have distances ≤r+2 after changes and any other affine correction differs by weight ≥4r. Each minority point reduces the distance on its matched phase by one and increases it on seven others by one, hence Σd_a=8r+6t. Returning b to b₀ changes exactly t transverse coordinates in the marked half, giving the full matched optimal baseline if all opposite rows use their best corrections.

A nonbest opposite row pays at least 2r−2t extra cross errors. Its total cross room is at most 13r−2−6rt. Thus at most six opposite rows depart when t=0, at most three when t=1, and none when t=2. Counting both halves gives at most six changed rows before the whole-board comparison. The k-row edit bound gives at least 6rk−2 binom(k,2) excess, which is above 13r−2 for 3≤k≤6 and r≥16. Hence at most two rows differ from the matched optimum.

## Bootstrap from a second half instead of a perfect half

Suppose a q-row board has total M≤M₀+12r−2. If every affine half had neither the optimum nor the second cost, the [exact third cost at q/2](https://github.com/eliottcassidy2000/math/blob/1af52303d49a6197677ae9818b19c2d9c040ef3e/research/additive_seam_third_cost_one_row_annihilator_20261213.md) would make each half cost H≥q²/64. Half averaging gives a direction with m≥q/16 and also m≤M−4H≤q/4. The [five-clique bound](https://github.com/eliottcassidy2000/math/blob/719df9bc327e3573841a764b42b88b6c83c81ad6/research/littlewood_additive_seam_all_ranks_five_clique_induction_20261213.md) on this interval gives M≥161q²/2560−3q/8, above M₀+12r−2 for q≥131,072. Thus there is either an optimal half or a second-cost half.

If it is second-cost, undo its single edit in the full board. The inside count decreases by 3r, while across the half at most 4r edges toggle, so the full error count increases by at most r. The revised board has an optimal half and total at most M₀+13r−2. By the stability lemma it differs from a full optimal assignment in at most two rows. The original then differs from that optimum at at most three rows. Choose a normal annihilating the span of the differences of those rows but not annihilating the common fiber direction; this is possible since the first span has dimension at most two and the fiber direction has dimension n−3. The half avoiding those rows then cuts every fiber in half, is untouched, and is optimal. Apply the same stability lemma to the original board, obtaining at most two edits in either case.

## Attainment and classification

A single edit costs either 6r or 8r. Two edits cost the sum of their individual increases except for their shared edge. If they both toggle that edge, subtract twice its old-sign increment: subtract 2 if it was good, add 2 if it was bad. Therefore the smallest two-edit excess is 12r−2, exactly in the case stated. It occurs by choosing any two distinct fibers and for both rows a covector evaluating to one on their difference and nontrivial on the fiber direction, which is possible because that difference is outside the direction. This proves the fourth cost, not a claim about smaller ranks or larger defects.

# A growing seam window, and the first ten exact costs

The [finite-edit theorem for fixed windows](https://github.com/eliottcassidy2000/math/blob/93590183c9cd414040cc2cf0dc54634d43cc47b0/research/additive_seam_fixed_linear_window_finite_edit_theorem_20261213.md) has an explicit growing version. For every n≥16 and q=2^n, any unrestricted assignment at cost
    M≤M₀ + (n−8)q/16
differs in at most **floor((n−8)/6)** rows from an optimal assignment, where M₀=8 binom(q/8,2). Thus the edit model applies to a window of order q log q, not only fixed multiples of q. Its original flats and change covectors are decoded from the mask as in the fixed-window theorem.

## Quantitative induction

The conditional majority repair is uniform: for a board containing an optimal half and with excess ≤Dq, it gives t≤8D/3 minority sites in the common cross word and at most 16D opposite rows using nonbest corrections, provided r=q/16>16D. Indeed each such opposite row costs at least 2r−2t≥r, and the available budget is 16Dr. Thus at most 19D rows change from a matched optimum. If q≥456D, then for the number k of changed rows, k−1≤q/24. The edit inequality
    Dq≥3kq/8−k(k−1)
now gives k≤3D. This bound is valid whenever the numerical hypotheses above hold; the majority proof uses no asymptotic assumption beyond keeping r larger than the indicated budgets.

Set C_n=(n−8)/16. At n=16 the [third-cost theorem](https://github.com/eliottcassidy2000/math/blob/1af52303d49a6197677ae9818b19c2d9c040ef3e/research/additive_seam_third_cost_one_row_annihilator_20261213.md) supplies an optimal half for C₁₆=1/2. Inductively, the average half defect per row is at most C_n/2+7/32≤C_(n−1) for n≥17. Choose one such half and repair its s≤3C_(n−1) edits. The full repaired excess budget D≤C_n+s≤4C_n satisfies r>16D and q≥456D for every n≥16. Hence the original is within 3D+s≤15C_n rows of some optimal assignment. As 15C_n−1<n−3, there is a normal constant on the edited rows and nonzero on the original common fiber direction. The half avoiding the edits is optimal. The conditional proof at D=C_n gives k≤3C_n for the original. If k>floor((n−8)/6), then (3/8)k−C_n≥1/16 by the common denominator 16; but the edit inequality would imply q/16≤k(k−1)≤9C_n², false for n≥16. This proves the growing window.

## Exact first ten for n≥18

Write r=q/16. Through excess 16r+2, the possible excesses are exactly
    0; 6r; 8r; 12r−2, 12r, 12r+2; 14r−2, 14r; 16r−2, 16r.
At n≥18 the [fourth level at q/2](https://github.com/eliottcassidy2000/math/blob/f8416e4edfe34f887200049f0824c01d35738c7b/research/additive_seam_fourth_cost_two_row_stability_20261213.md) is exact. If no affine half had any of its first three costs, all would have H≥q²/64+q/8−2. Half averaging gives a direction with m≥r, and the direction ceiling gives M≥4H+m≥M₀+17r−8, above this window. Thus some half is optimal, second, or third.

An optimal half requires no repair. Undoing a second-level edit can increase full cost by up to r (inside decreases by 3r, across exactly 4r toggles), and undoing a third-level edit never increases it (inside decreases by 4r). The repaired full board then has an optimal half and excess at most 17r+2. In the majority calculation, Σd_a−8r is even and at most 16, so t≤2. At most eight total rows can differ from the matched baseline: for t=0 there are at most eight opposite edits, for t=1 at most five, and for t=2 at most two. Three or more edits would cost at least 18r−6 (through eight edits), exceeding 17r+2. So the repaired board is within two edits. The original is within three, has a fresh optimal half avoiding those rows, and hence is within two as well.

Two cheap edits each cost 6r and give 12r−2, 12r, or 12r+2 according to their shared pair. With one cheap and one expensive edit (alone 8r), or two expensive edits, the +2 option is impossible: an expensive covector vanishes on the whole fiber, so cannot toggle their pair if it was originally bad. The −2 and zero options both occur by choosing different original fibers and choosing whether both covectors toggle the join. Cheap covectors realizing either evaluation can be chosen nonzero on the kernel, since the pair difference is outside it. The +2 option for two cheap edits occurs within a single fiber by taking both evaluations one. This realizes the list and excludes all other costs in the window.

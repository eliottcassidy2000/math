# Every fixed linear error window is a finite row-edit problem

Let q=2^n, M₀=8 binom(q/8,2), and fix any real C≥0. For all sufficiently large n (depending only on C), **every unrestricted additive-seam assignment of total M≤M₀+Cq differs in at most floor(8C/3) rows from a minimizing assignment.** Its minimizing mask, the edited rows, and the change covectors are all uniquely recoverable from the bad-pair mask. In particular every fixed linear window above the minimum has a finite, rank-independent description of its spectrum.

Use the [all-rank minimum and its eight-fiber rigidity](https://github.com/eliottcassidy2000/math/blob/6966bb0372208cef3291c9da204542fc7a703689/research/hardy_additive_seam_all_ranks_after_gap_seed_20261213.md), the [third-cost classification](https://github.com/eliottcassidy2000/math/blob/1af52303d49a6197677ae9818b19c2d9c040ef3e/research/additive_seam_third_cost_one_row_annihilator_20261213.md), and the [fourth-cost majority repair](https://github.com/eliottcassidy2000/math/blob/f8416e4edfe34f887200049f0824c01d35738c7b/research/additive_seam_fourth_cost_two_row_stability_20261213.md). No property of prime targets is assumed.

## Stability relative to any optimal half, for fixed C

Write r=q/16 for the eight equal fiber sizes in an optimal half. With the usual cross word b+δ_a+g_x, choose minimizing affine corrections g_a and residuals R_a of weights d_a. We have
    Σd_a≤8r+16C,    d_a+d_c≥2r,
as the cross budget is at most 8r²+Cq. Thus any pair sum is at most 2r+16C by pairing the other six. For r>16C, the affine differences g_a+g_c are constant on each fiber, because a nonconstant-on-fiber difference stays exactly half-dense even after adding the two indicator fibers. Also each residual pair overlaps in at most 8C sites.

Subtract a common affine offset. On each mixed fiber, at most one of the eight residuals chooses its larger side, whose size is at least r/2>8C. Let t be the total size of all smaller sides. Each such site belongs to at least seven residuals. Consequently
    21t≤Σ_(a<c)|R_a∩R_c|≤(7/2)(Σd_a−8r)≤56C.
Hence b is a phase word b₀ changed at t≤floor(8C/3) sites. The parity of b₀ on eight phases is even: the smallest d_a lies between r−8C/3 and r+2C (use the pair bound against that minimum, and the average); with odd phase parity every b₀+δ_a instead has distance 0 or 2r, which cannot approach r after t point changes for large r. Non-phase-affine corrections have distance 4r for any pure phase word. The even b₀ determines the full matched optimal baseline. Its minimizing corrections stay the same under t changes for large r, since distinct affine words differ on at least 4r sites.

Each nonbest opposite-half row adds at least 2r−2t cross errors. Thus only O_C(1) such rows can occur. Together with the t transverse edits in the first half, this puts the board within k=O_C(1) row edits of an optimum. Any k edits increase the total by at least 3kq/8−2 binom(k,2), summing the one-row costs and allowing each shared edge to correct that sum by at most two. Therefore k≤floor(8C/3) for sufficiently large q, with fixed C. This proves the claim whenever an optimal half exists.

## Bootstrap to arbitrary boards

It suffices first to prove the existence of an optimal half for the ladder C_j=1/2+j/16. The base j=0 follows from the third-cost theorem. Suppose the preceding rung is proved and take a q-row board of excess at most C_j q. The average error count on a named affine half is ((q/2−1)/(2(q−1)))M. Subtract M₀(q/2) and divide by q/2; the resulting normalized excess is at most
    C_j/2 + 7/32 − (C_j−7/16)/(2(q−1)) ≤ C_{j−1}.
Select a half no worse than the average. By induction, for q sufficiently large its assignment is within s≤floor(8C_{j−1}/3) rows of a minimizing half. Change its s rows in the full board accordingly, extending each correction by either lift of the half covector. This creates an optimal half and increases the full cost by at most s q. The conditional proof at budget C_j+s shows the repaired full board is within a bounded number of rows of a full optimum. Thus the original board itself is within a bounded number, say k, of that full optimum.

Choose a normal constant on the edited row set, but not annihilating the common fiber direction: the row-difference span has dimension at most k−1, smaller than n−3 for all sufficiently large n. The affine half avoiding the edited rows then splits every original fiber evenly. It is untouched and optimal. This completes the rung. For any C choose a rung C_j≥C and apply the conditional proof with C itself to recover the sharp stated bound on edits.

## Exact finite spectrum and inverse

For a baseline kernel K and edited addresses x_i, let δ_i be the nonzero change covectors. Let a count those nonzero on K and b count those vanishing on K. The exact excess is
    3aq/8 + bq/2 − 2 Σ_{i<j with δ_i(x_i+x_j)=δ_j(x_i+x_j)=1}(1−2·1_{x_i+x_j∈K}).
This follows by deleting the twice-counted toggle of each shared comparison, and every such physical edit is realizable. The finite patterns for fixed k stabilize: split off the three quotient coordinates; translate the first address to zero; the remaining kernel coordinates of the k addresses span at most k−1 dimensions. Keep those dimensions and at most one extra kernel coordinate to record whether any edit that vanishes on that span nevertheless acts nontrivially on K. Its value may be set independently for each edit. This encodes every pattern in ambient dimension ≤k+3, and every pattern lifts by unused coordinates. Therefore a fixed C reduces to a finite signed pattern enumeration, not just a bound on the number of costs.

For recovery, two distinct optimal masks differ on at least q²/16 pairs, whereas a bounded number of edited rows changes only O_C(q) pairs. The optimal mask is unique. Relative to it, a truly edited vertex has at least q/2−(k−1) changed incident pairs; an unedited vertex has at most k. The edited vertices are uniquely separated for large q. The edge differences to unedited sites determine each covector: those address differences span the whole space, since there are more than q/2 of them. The invisible gauge of the assignment does not affect this mask-level inverse.

This is asymptotic in rank for each fixed C; it is not a classification for a window of quadratic width or for C growing arbitrarily with q.

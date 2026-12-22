# Exact query curve for the deleted forest star

[Neményi's sharp intersection determinant](https://github.com/eliottcassidy2000/math/blob/2ccba7bcc8f1e16ecc02b20e9b441addca69fbef/research/nemenyi-erdos600-full-forest-intersection-overlap-sharp-deletion-constant.md) identifies the j B-only edges as an exchangeable star in the aligned sparse #600 boards. What is the cost if the observer is allowed to query individual membership bits of that star, rather than inspect the full forest or read a vertex's parent?

Write α,β for the radial and standard eigenvalues of the transfer-current star kernel under B. The probability q_r of no hit after inspecting r distinct edges under B is exactly
    q_0=1,
    q_r=(1−β)^(r−1) [(1−r/j)(1−β)+(r/j)(1−α)], r≥1.
Indeed a principal r-submatrix of βI+(α−β)J/j has one exceptional eigenvalue β+(r/j)(α−β). For the rooted forest, the transfer-current avoidance determinant is also the ratio of partition determinants on deleting the queried edges. Under A the transcript is all zero. Thus TV=1−q_r and equal-prior Bayes error q_r/2. An adaptive strategy with at most r queries cannot do better: until a first hit every transcript is the same, and any fixed ordered list of distinct star edges has identical law. Randomized choices obey the same bound by conditionally fixing the seed.

For z=o(1), jβ→1 and j(1−α)→1, giving the following limits:
- r/j→t: q_r→(1−t)e^(−t).
- r=j−k, k fixed: j q_r→(k+1)/e.
- If k=o(j) but grows, q_(j−k)~(k+1)/(ej).
Thus genuinely linear coverage is needed for constant discrimination and only bounded omissions keep the O(1/j) deficit. Even reading every B-only edge does not attain the full symmetric-observation overlap constant at critical z: it gives Z_C/Z_B, not Z_C/Z_A.

## Expected query budgets

Stop at first hit or at the selected cutoff r. Under A cost is r and under B mean cost is Σ_(s<r)q_s. For r/j→t, uniform convergence of the displayed avoidance curve gives B cost/j→ t e^(−t), by integrating (1−x)e^(−x). The equal-prior expected fraction of reads and distinguishing TV tend to
    C(t)=t(1+e^(−t))/2,       V(t)=1−(1−t)e^(−t).
In particular reading to completion until any hit costs only j/e on average under B and (1+1/e)j/2 under equal priors. No randomization or feedback on the negative branch improves the limiting expected-budget curve within these physical membership queries: after fixing any private seed the strategy has a deterministic negative-branch cutoff, and post-hit reads are useless. The curve V(C) is concave since its slope is 2(2−t)e^(−t)/[1+(1−t)e^(−t)], strictly decreasing (derivative sign t−3+e^(−t)<0). Mix cutoffs and apply Jensen. This does not price queries of arbitrary forest edges or the different parent-bit experiment.

## Archive routes
- [Gilbreath exit zero-query cost](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/research/gilbreath-exit-zero-query-cost-versus-memory.md) distinguishes a single final decision bit from the number of physical reads.
- [One-return-star surgery](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/05-knowledge/results/session317_exact_anchor_atlas_20261113/ONE_RETURN_STAR.md) preserves an exact radial carrier and distinguishes it from its coordinate data.
- [Nine-site chiral linked deletion](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/05-knowledge/results/slack_seminar_linked_deletion_nine_site_chiral_blocks_20261210.md) asks how much of a named deletion ledger must be read before it detects a structural difference.

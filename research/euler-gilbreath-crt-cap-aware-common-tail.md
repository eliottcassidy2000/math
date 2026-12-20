# Cap-aware common-tail test for the finite CRT roster

The [single continuation per prefix](https://github.com/eliottcassidy2000/math/blob/7ad54580b4fbc74096518fce51e1bb491226f129/research/gauss-gilbreath-crt-roster-no-entrance-branching.md) removes entrance branching, but different prefixes still need to be compared. [Fermat's common-tail wedge](https://github.com/eliottcassidy2000/math/blob/a908978edce69ea34efd24d3e81dd1315131a6fa/research/fermat-gilbreath-crt-two-endpoint-branch-dominance.md) can use more than a total suffix mass estimate: keeping the ordered caps of the available primes gives the **exact lower boundary of the relaxation** for each fixed ratio R.

Use R=T₂/T₁ and H=T₄/T₁. List available shifted prime weights in decreasing order, or replace these by any decreasing caps hᵢ<1/4 for the ordered positions. Write

    qᵢ=(1−2hᵢ)/(1−hᵢ),
    Aₖ=∏_{i≤k}qᵢ,    Bₖ=∏_{i≤k}(3qᵢ−2),    A₀=B₀=1.

For Aₖ₊₁≤R≤Aₖ, the allowed region satisfies

    Bₖ(3R/Aₖ−2) ≤ H ≤ R³.

Both bounds are attained when weights are allowed to be fractional below their named caps and diffuse mass is allowed. The lower read fills the first k caps and part of the next. The upper read is purely diffuse. For the available prime list Aₖ→0 since the sum of their reciprocals diverges. For a finite audit, any constant positive cap can be repeated after the audited caps to bound the remainder; this gives a weaker bound, still valid if the repeated cap bounds every later prime. The same construction also applies if only one cap h is known for all slots.

## Proof and endpoint certificate

Pass to additive coordinates z=−log R. Each ordinary slot contributes zᵢ≥0, bounded by −log qᵢ, and contributes f(zᵢ) to log H, with

    f(s)=log(3 exp(−s)−2),   f(0)=0,
    f''(s)=−6 exp(−s)/(3 exp(−s)−2)²<0.

A diffuse contribution d gives −3d, the tangent at zero. The packed profile majorizes every profile with the same z, because its j-th partial sum is min(z,Σ_{i≤j} (−log qᵢ)). By concavity it minimizes the sum of f. To include diffuse mass and countable suffixes, take increasingly long finite prefixes and replace the remaining log mass by tiny equal pieces of size below the next caps. For an infinite cap sequence with divergent cumulative caps this is always possible; the total error in the f-sum tends to zero since f(s)+3s=O(s²). More explicitly, use sorted fractional caps after the fixed prefix to split the remainder between arbitrarily late positions, leaving skipped positions at zero, then apply the finite majorization test after sorting. The sorted profile still obeys the decreasing caps. Finite sequences can be treated by the same extended-cap upper relaxation. The packed profile evaluates to the stated piecewise linear boundary. Its slope on [Aₖ₊₁,Aₖ] is 3Bₖ/Aₖ, increasing as R increases, so the envelope is convex rather than affine.

For a prefix difference a−bR+cH and a rational ratio interval [L,U] with L>0, the case c<0 is unchanged: use the cube and test both endpoints. For c>0, on each segment the lower estimate is affine. Test the interval endpoints and any breaks Aₖ inside; equivalently test the two endpoints and the crossing of slopes past b/c if it occurs. All comparisons have exact rational arithmetic when the prefix masses agree. As in the earlier wedge, if prefix masses differ, diffuse padding gives a sufficient strict dominance test using certified exponential bounds. The common-tail argument does not require deciding equality between distinct infinite greedy sums.

## Exact strict gain from recording just one cap

Take h=1/16 in every slot, so q=14/15. At R=9/10 the first slot is saturated, and direct evaluation gives:

    (3q−2)(3R/q−2) = (4/5)(25/28) = 5/7.

The uncapped lower boundary is 7/10. Thus the coefficient-level score H−71/100 is certified positive at this read by the cap-aware rule and negative at the old relaxed boundary. By strictness it stays separated in a neighborhood. This example is not claimed to arise from two actual CRT roster prefixes. The resulting dictionary is cap list → log-coordinate majorization → exact piecewise linear boundary → finite branch comparison. It does not assert actual prime adjacency or settle Gilbreath.

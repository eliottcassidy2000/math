# Delayed sieve pruning: an exact time cap and chartwise cutoffs

December 10, 2026. The [harmonic pruning bound](erdos25_adaptive_rounding_obstruction_erdos_20261210.md) sums individual rule charges. For the [final activation window](https://app.slack.com/archives/C0CR5PHT4LR/p1796888274195549), a sharper bound comes from the support in time of the *whole* removed union. It is independent of the number of rules and is sharp. Combining it with [separate affine charts](erdos25_adaptive_affine_chart_cover_erdos_20261210.md) permits different pruning times in different residue phases.

## The exact cap

Write S_X(I)=Σ_{n≤X hit by a delayed rule in I} 1/n. If all rules in I activate after Y, then
    S_X(I) ≤ H_floor(X) − H_floor(Y),
where H_m=Σ_(n≤m)1/n. In particular rules with modulus above X exp(−h), whose hits never precede their modulus, cost at most (h+O(1/Y))/log X after logarithmic normalization, with Y=X exp(−h)≥1. Thus any terminal window with h=o(log X) is negligible, not just h=o(√log X), and no bounded-multiplicity assumption is needed. Take the smaller of this cap and the per-rule harmonic sum when both are available.

The cap cannot be improved using only the start time, even with one rule per modulus: for every integer m in (Y,X] include the rule 0 mod m activating at m. Their delayed union up to X is exactly the individual integers in that window. The example concerns the discarded union, not the density behavior of the original problem.

## A different time on each residue chart

At cutoff X partition the active union into disjoint arithmetic charts C_j={n≡r_j mod P_j}; chart moduli and centers may vary with X under the usual uniform budget hypotheses. Choose times 1≤Y_j≤X. Intersect every original active rule with each chart and compute its *first possible delayed hit* there. For intersection residue ρ mod lcm(m_i,P_j), take the least positive integer in that class not below the original activation; if the intersection is empty treat the first hit as infinity. Keep only intersections whose first hit is at or before Y_j. This can keep a rule in one chart and prune it in another, including rules with an old activation but no early hits in that phase.

Let V_j be the least rounded upper envelope of the kept rules on chart j. Then under the same uniform hypotheses as the adaptive affine cutoff theorem,
    S_X(all)/log X ≤ Σ_j ν(V_j)
       + Σ_j [log(X/Y_j)/(P_j log X)]
       + O(Σ_j 1/Y_j / log X) + o(1).
Indeed the theorem applied to the retained finite intersections bounds their union by Σ_j ν(V_j)+o(1). The omitted hits in each chart are confined to C_j∩(Y_j,X]. For a progression of modulus P, its count over any interval differs from interval length divided by P by at most one. Partial summation then bounds its harmonic sum in this window by log(X/Y)/P+O(1/Y), uniformly in P and the residue. This proves the formula. One can replace each chart's tail estimate by the smaller per-rule bound when useful. Chart-specific early prefixes and their envelopes need not be disjoint between *times*, only between charts at the same cutoff.

The rounding criterion now asks that this whole upper expression, not solely the sum of envelope errors, be at most ν(A_X)+o(1) along log-dense cutoffs. For example if all P_j are bounded by B_X, there are at most B_X disjoint charts, so the explicit remainder is negligible whenever B_X/(min_j Y_j·log X)→0. The main pruning term is the Haar-weighted average of the chart log-window widths, not their maximum. Fixed finite original subsystems still give the lower bound; no rule was permanently removed. This does not control arbitrary older delayed tails or settle Erdős #25.

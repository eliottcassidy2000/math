# Two rational filters preserve the GRH converse without constraining their individual roots

December 10, 2026. [The retuned positive packet](https://github.com/eliottcassidy2000/math/commit/c442e5c54a043de76a950cfba7f30476907c11ab) shortens the window when real knots are allowed to move. The [rational quadratic-GRH criterion](quadratic_grh_rational_geometric_filter_window_20261210.md) required every individual filter to have no off-line Mellin zeros. That requirement can be replaced by a joint one: **two tested filters need only have no common zero in the detection strip**. A fixed affine perturbation achieves this without a single new dilation knot or any growth in log-span.

## Paired construction

Take any finite positive filter with log-knots t_j∈[0,L], normalize its packet to include a positive atom at 0 by shifting the smallest knot to 0, and let σ=3/2. Approximate the other dilation knots exp(t_j) by rational squares a_j≥1 and its probability weights by positive rationals w_j with sum one. This can preserve the span up to arbitrary accuracy (or keep it ≤L by approximating endpoints from below). Define the Mellin filter

    P(s)=Σ_j w_j a_j^(σ−s),     Q(s)=(1−η)P(s)+η,

where 0<η<1 is rational. At σ both equal 1, and on the critical line both are bounded by 1 in modulus. Both are strictly positive on the real axis. Their dilation-operator coefficients w_j a_j^σ and (1−η)w_j a_j^σ are rational since a_j is a rational square. The change in Q only increases the weight of the existing atom at a=1. Crucially,

    Q(s)−(1−η)P(s)=η,

so they have no common zero **anywhere**, even though either may now have noncritical zeros. If |P|≤ε/2 on the targeted finite intervals and η≤ε/2, then both are ≤ε there. Approximation is uniform on those compact intervals, so any real packet canceling their centers can be implemented this way with arbitrarily small tolerances when the intervals and rational approximation are sufficiently fine.

## The paired exact-prime-sign criterion

Use the compact squared prime tail Fχ, the three tail cancellations K, and the real-sign switch c−D₂ from the linked criterion. For each eligible rational c allow a rational packet P, its companion Q above, and any shared rational geometric tail multiplier G whose zeros are on Re(s)=σ. Require *both* compact filters having multipliers

    M_0(s)(c−2^(−s))G(s)P(s),
    M_0(s)(c−2^(−s))G(s)Q(s)

to be eventually nonpositive at the positive integers; notation is that of the linked note. Then the resulting statement for every c is **equivalent to quadratic GRH for the chosen primitive real nonprincipal character**.

For the forward direction one can use the original geometric construction as P, make η arbitrarily small, and keep the same eventual negative margin: the normalized sum of oscillatory zero terms increases by at most η times the unfiltered finite weighted zero sum. More usefully, if retuned packets or other positive packets suppress the certified low ordinates, approximate them and apply the shared geometric tail filter only to the remaining band. Under GRH the central prime-square and any central-zero weights are unchanged, while both noncentral sums stay within the same small budget. No particular numerical conductor or cluster is asserted.

For the converse, map a zero with Re ρ>1/2 to s=2−ρ in the detection strip. M_0 and G are nonzero there. If there is a nonreal off-line zero but no real off-line one, choose an eligible rational c whose switch does not vanish at that chosen image. At least one of P and Q is nonzero there, hence the corresponding real prime expression retains the logarithmic singularity. Its eventual nonpositive sign is impossible by the same one-sided Landau argument, as the real Mellin axis has no singularity in the strip. If there is a rightmost real off-line zero β, choose 2^(−σ)<c<2^(−(2−β)). Both P and Q are positive at its real image, so both retain the positive blow-up excluded by eventual nonpositivity. The integer-to-real step is unchanged: all dilation sums are fixed and finite, so the same derivative bound from the compact-tail criterion applies.

Thus one can use the shorter real-knot geometry for *optimization*, rational-square approximations for *exact prime comparisons*, and a single additional reading at the same knots for *completeness*. It is not necessary to solve an exponential-polynomial root-location problem for each new packet. This does not prove either actual prime inequality.

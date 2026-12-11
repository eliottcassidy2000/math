# Typical long reports in the five-window optimum: an exact transfer CLT

2026-12-11. The [odd-window extremum](kaczynski_odd_sliding_clock_layers_exact_long_report_optimum_20261211.md) omits nearly two thirds of the longest reports when m=5. That is not typical of a uniformly random optimum. The all-order 15-state census gives a different limit, with an explicit Gaussian fluctuation law.

Let N=5+t, choose a minimum-count bank uniformly, and let X_t count its **omitted** reports of span four. Let λ(z) be the Perron root near z=1 defined by

    (λ³−z²) [λ²(λ−1)−z] − z³(λ−1)=0,

taking the positive solution λ(1)=1.5213797068… of λ³=λ+2. Then

    (X_t−μt)/(σ√t) ⇒ N(0,1),
    μ = [d/du log λ(e^u)]_(u=0) = 0.28789793338…,
    σ² = [d²/du² log λ(e^u)]_(u=0) = 0.26155997206….

In particular the kept long-report fraction tends to 1−μ≈0.71210, whereas minimizing it across all optimum banks gives 1/3. The Gaussian law concerns the uniform set of exact optimum banks, not a generator of random physical Rule 30 data.

## Weighted transfer and polynomial

Enumerate partial window pairings by singleton position 0,…,4, and for each by recursively pairing the smallest remaining position to an available partner in increasing order. The fifteen states have indices 0,…,14. The repeat/swap moves in the earlier note make states 0,1,2 sinks, and 12,13,14 transient without loops. The remaining nine states 3,…,11 form one primitive component with the following live transitions, where a z marks a newly omitted span-four report:

    3→5(z); 4→8(z); 5→11(z); 6→5(z);
    7→4,7; 8→3,10; 9→8(z); 10→7,4; 11→6,9.

In particular state 7 has a self-loop. This list follows directly by checking whether the carried partner was at old position 1 (zero-based) for each possible renewal. The initial weight contributes one z exactly when positions 0,4 are paired; it changes the final large-t prefactor rather than the Perron root. For a right eigenfunction h of the live component the equations give h₆=h₃, h₉=h₄, h₇=h₁₀=h₄/(λ−1), and

    h₃=(z²/λ³)(h₃+h₄),     h₄=(z/λ²)(h₃+h₄/(λ−1)).

Eliminating h₃/h₄ gives the displayed polynomial. At z=1 substitution verifies the cited λ and the positive eigenfunction throughout this component, so it is the Perron root.

## Fluctuation calculation

The weighted sum of all optimum banks is the positive initial vector times the tth transfer power times the all-one terminal vector. Near z=1, analytic finite-dimensional Perron–Frobenius gives it as c(z)λ(z)^t plus an exponentially smaller analytic term, with c(1)>0. Thus the normalized mgf has the ordinary log quasi-power expansion. Substituting z=exp(iu/√t) and centering gives the normal limit. The variance is strictly positive: for the stationary finite-state Markov chain formed by the Perron eigenvector transform, a zero asymptotic variance of an additive edge weight requires the difference from its mean to be a coboundary. This follows by solving the finite-state Poisson equation and subtracting a bounded martingale endpoint term; the residual martingale has zero variance only if all edge defects are zero. Here the self-loop at 7 has mean edge reward zero, while the cycle 3→5→11→9→8→3 has total reward three in five steps. Their mean weights cannot agree. The numerical constants follow by implicit differentiation of the displayed polynomial; the derivative formulas, rather than their rounded values, define the constants exactly.

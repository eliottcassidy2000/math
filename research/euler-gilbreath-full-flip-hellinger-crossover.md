# Exact strong-signal Hellinger crossover on the full flip chart

This is a counterpart to [the component-overlap separation bounds](https://github.com/eliottcassidy2000/math/blob/ceae2f31ac1055c64c2e219b39521977a9767a59/research/gilbreath-gaussian-overlap-deficit-threshold.md), for the full flip code j=Q. It concerns the Hellinger affinity E√L, not the testing overlap E min(1,L).

Put a=√(2λ/Q), and let Z be standard normal. Full folding gives the one-lane likelihood exp(−a²/2) cosh(aZ). Write h(a) for its affinity, and h_sep(a)=√2 exp(−a²/8) for the sum of the affinities of the two individual weighted components. Define the finite strictly positive constant

    K = (1/(2√(2π))) ∫_R [ exp(u/2)+exp(−u/2)−√(exp(u)+exp(−u)) ] du.

Then as a→∞,

    1−h(a)/h_sep(a) ∼ K exp(−a²/8)/a.

For Q lanes, the ratio of the exact affinity (including the paired coordinate) to the sum of the weighted-component affinities is exactly (h(a)/h_sep(a))^Q. Consequently if Q exp(−a²/8)/a → τ in [0,∞], this ratio tends to exp(−Kτ), interpreted as zero at infinity. The paired coordinate cancels from this ratio.

Proof: write the deficit as the expectation of the sum of square roots minus the square root of the sum. Relative to h_sep it is exactly

    exp(−a²/8)/(2a√(2π)) ∫_R exp(−u²/(2a²))
      [exp(u/2)+exp(−u/2)−√(exp(u)+exp(−u))] du,

by substitution u=aZ. The bracket is positive and is bounded by exp(−|u|/2) (the square root of the sum is at least the larger of the two separate square roots), so dominated convergence applies. The product formula follows from independent coordinates and the full sign cube.

Writing x=λ/(4Q)=a²/8, the full-flip affinity crossover is therefore centered at x=log Q−(1/2)log log Q+O(1). This exact window is for affinity in the iterated Gaussian model. It does not establish a necessary window for the testing overlap or a result for prime data.

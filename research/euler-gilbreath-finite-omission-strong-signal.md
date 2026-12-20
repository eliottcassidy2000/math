# Strong-signal counterpart to the weak-signal omission staircase

In the iterated Gaussian omission model, fix j≥0 and let λ→∞ after taking the row-length limit. Write T_j(λ) for testing TV with the paired score retained. Then

    1−T_j(λ) ∼ 2^(j/2) · 4 exp(−3λ/8) / √(6πλ).

Thus binary popcount controls individual steps at weak signal, as in [Weil's weak-signal calculation](https://github.com/eliottcassidy2000/math/blob/7193c9101003a017c083ca6aa3fb1f3522a16acc/research/gilbreath-adjacent-omission-weak-signal-popcount.md), but at strong signal each fixed extra omission multiplies the testing overlap by √2. The rate is for fixed j, not uniform for a growing omission count.

In the [finite-omission law](https://github.com/eliottcassidy2000/math/blob/deffbbf2809956cdbb4874347ba4c108cb920088/research/gilbreath-three-quarter-minus-one-folded-critical-window.md), put K=2^j. The alternative is a uniform mixture of K Gaussian shifts, each with squared norm 3λ: paired shift √λ, and lane shifts ±√(2λ/Q) on a chart of size Q. Write F_h for a component likelihood including its weight 1/K. With the standard-normal reference, the overlap of the mixture is E min(1,Σ_h F_h). It is bounded above by Σ_h E min(1,F_h). The excess of this upper bound over the actual overlap is at most Σ_(h<g) E min(1,F_h,F_g): for nonnegative numbers the sum of individual capped terms minus the cap of the total is no more than the sum of all pairwise minima (sort by size, then bound by the sum of all except the largest).

For distinct shifts μ_h,μ_g, use min(1,F_h,F_g)≤(F_h F_g)^(1/4). Its expectation is

    K^(-1/2) exp(−3λ/8 − ||μ_h−μ_g||²/32).

The squared pairwise separation is at least 8λ/Q, so with fixed j all cross terms are exponentially smaller than a single overlap.

Put σ=√(3λ) and c=log K. Integrating the weighted single likelihood at its crossing of one gives

    E min(1,F_h) = Φ(−σ/2−c/σ) + K^(−1) Φ(−σ/2+c/σ)
                 ∼ K^(−1/2) · 4 exp(−σ²/8)/(σ√(2π)).

The asymptotic follows directly from the Gaussian tail ratio Φ(−x)∼φ(x)/x (by integration by parts). Sum the K terms. The contrast with weak signal is structural: in the strong-signal overlap the finitely many distinct signed alternatives contribute separately; at weak signal nearby alternatives instead cancel by the exact dual mask rules.

This concerns the iterated Gaussian model, not actual prime distributions.

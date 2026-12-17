# Direct pair-window averaging has a linear Hardy–Littlewood inverse

Instead of applying [the fractional taper](https://github.com/eliottcassidy2000/math/blob/15ea9414a4e68fac3d5980c12add199b0be19e33/research/littlewood-hardy-littlewood-compact-fractional-window.md) to a cumulative count, apply a compact exponential weight directly to the named pair measure. This changes the observable and incurs **no derivative loss**. With uniform window error the weighted count error is linear; with local L^p window error the exponent is p/(p+1), sharp for general monotone counting models.

Let c=2 C_2 and μ be the late log-scale measure with mass (log p)^2/p at log p for every twin start p, minus c ds. Take μ=0 before a fixed cutoff. With a,h>0 read
    H(t) = integral_(t-h,t] exp(-a(t-s)) μ(ds).
For a=2 and h=log 2 this is exactly
    X^(-2) sum_(X/2<p<=X, p+2 prime) p(log p)^2 - 3c/8.
No primes below X/2 are read. This is a genuinely nonconstant weight, not an ordinary dyadic count.

Write T_a = [exp(-a u)1_(u>=0)]*μ. The cutoff convention makes H=T_a-exp(-ah)T_a(.-h) exactly, including at prime atoms. Invert by the geometric sum over previous windows. The desired centered log-square-weighted cumulative count divided by X is E=T_1, up to an exponentially small initial term. Since (D+a)T_a=μ=(D+1)E,
    E = T_a + (a-1)[exp(-u)1_(u>=0)]*T_a .
This identity, and its reverse with a and 1 swapped, are bounded convolutions. With no differentiating of the measurements, H(t)->0 iff E(t)->0; partial summation then gives the twin count asymptotic and the [triangle deficit](https://github.com/eliottcassidy2000/math/blob/d85ab97d08f86b4c85351f5dfd9cce938c984d8a/research/heraclitus-twin-triangle-deficit-two-log-windows-pell-recovery.md). Quantitatively the normalized unweighted count error is E/c+O(1/log X) when E is bounded, by integrating 2/(u log^3 u) against the log-square-weighted cumulative sum. The latter normalization error is separate from the inverse bound.

Both filters are bounded in every discounted L^p norm (discount below min(1,a)), by the weighted version of Young's inequality. Local sliding L^p cancellation on intervals of fixed log length suffices by geometric summation. For a pointwise estimate at finite p, average E over short intervals on each side of t of width δ. Monotonicity of the weighted cumulative count controls the possible downward drift of 1+E/c by O(δ), and the mean error is O(ε δ^(-1/p)). Optimizing gives O(ε^(p/(p+1))). At p=infinity the pointwise linear estimate follows directly from the filters. The comparison uses readings up to t+1, allowing the forward short interval; the damping of initial history is the usual exponential transient.

For sharpness take a smooth late bump E of height and width δ with small slope, and define μ=(D+1)E ds. This is a valid signed discrepancy atop the positive density c ds; on the original X scale its smooth count has derivative <1 sufficiently late. The reverse bounded filters give window norm O(δ^(1+1/p)), or O(δ) in sup norm, against pointwise discrepancy of size δ. Rounding the smooth count at integers produces O((log X)^2/X) local read error by bounded variation of the prime weight; choose late enough windows to make it negligible. This proves sharpness for model data, not for actual primes.

The [lag-two window trade](https://github.com/eliottcassidy2000/math/blob/a4e4879255055b8c1d305ceb7ad0de4de6b5901a/research/hardy-littlewood-twin-triangle-window-blind-trade.md) explains why keeping the named pair mark matters. Here it also removes an analytic loss from the inverse. The arithmetic cancellation H(t)->0 is still open.

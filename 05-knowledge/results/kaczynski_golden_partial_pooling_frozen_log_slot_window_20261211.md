# The frozen partial-pooling crossover needs a logarithmic slot correction

The [warm crossover](kaczynski_golden_partial_pooling_additive_crossover_20261211.md) is a deterministic 1+e^(−ψs) factor across an O(1)-slot window. The frozen crossover is also O(1) slots, but it is centered **below the leading buffer by a multiple of log L**, and the added component is stable random rather than constant.

Take α,c fixed with the [partial-pooling threshold](kaczynski_golden_partial_pooling_sharp_buffer_threshold_20261211.md) h=h_* on the strictly frozen branch hc>c₁, and L=c log M+O(1). Put
 b=(1/α−1/c)/h,   κ=1/b−α∈(0,1),   τ=−log(αb),
so h I(αb)=1/c. Suppose along the sequence
 r=L/c−log M → r₀,
 H+1=hL−(log L)/(2τ)+d+o(1).
The cap is always integral; the statement is subsequential when rounding persists. Let Z have the positive κ-stable law of the marked Poisson clocks, with Laplace transform exp(−Γ(1−κ)E[V^κ]t^κ). Then
 W_hybrid/W_pool ⇒ 1+exp(ell/κ) Z,
 ell=−τ d+(κ−1)r₀−κ log α−(1/2)log(2πh)−log(1−αb).

Proof. Put n=H+1 and a₀=L/α−log(αM). Let a solve M P(Gamma(n,rate α)≤a)=1. The exact additive loss theorem above and W_pool∼exp(−γ−L/α) give the desired result once a−a₀→−ell/κ: the standalone cap loss divided by the pooled loss converges to e^(ell/κ)Z by the marked [frozen stable law](https://app.slack.com/archives/C0CR5PHT4LR/p1796970669423989). All constants here involve the first discarded index H+1, not H.

For |z|=O(log n), Stirling gives f_α(nb+z)∼exp(−nI(αb)+κ z)/(b√(2π n)). Integrating the local exponential density to the left divides by κ; the farther left portion is dominated by log-concavity as in the stable proof. Therefore
 log[M P(Gamma(n,α)≤a₀)] = log M−nI(αb)+κ(a₀−nb)
     −(1/2)log(2πn)−log(1−αb)+o(1).
The identities hb=1/α−1/c and I(αb)+κb=−log(αb)=τ simplify this to ell+o(1): the negative log-slot correction exactly cancels the gamma square-root prefactor. Finally the local lower-tail ratio at a₀+x tends to e^(κx), so the exact unit quantile differs by −ell/κ+o(1). This proves the constant and the fluctuation law. In particular simply setting H=hL+O(1), without subtracting the log-slot correction, gives pooled relative accuracy on this frozen branch.

These are statements about the gamma storage model; uniform arithmetic realization in both M and L remains a different issue.

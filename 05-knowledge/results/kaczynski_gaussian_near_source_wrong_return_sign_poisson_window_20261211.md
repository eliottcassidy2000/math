# When near-source Gaussian return signs stop being free

2026-12-11. Continues [Euler's near-source star saddle](https://app.slack.com/archives/C0CR5PHT4LR/p1797000396266769) and the [fixed-return conditional profile](kaczynski_gaussian_near_source_star_conditional_current_profile_20261211.md). The first scale at which prescribing the remaining return signs has a nontrivial additional probability cost is k/(2 log k), with a log-log correction.

Take k prescribed outward spokes at a vertex of the Gaussian circulation ensemble and L other spokes left unconstrained. Work in the equivalent model of k+L independent standard normals conditioned to sum to zero. Suppose
```
k/L = 2 log k − 3 log log k + c + o(1)
```
with fixed c. Conditional on the prescribed k positive signs, the number of positive (wrong-way) currents among the L remaining spokes converges to Poisson(λ_c), where
```
λ_c = e exp(−c/2)/(4 sqrt(π)).
```
Thus prescribing all L returns inward costs the additional relative factor exp(−λ_c). The wrong-way locations j/L and positive heights multiplied by the scalar tilt a converge to a Poisson process of intensity λ_c dx exp(−y)dy on x∈[0,1], y>0. This is a conditional statement at one star, not an independence assertion about several hubs.

## Exact centered tilt and a common random shift

Let a>0 solve
```
k [φ(a)/Φ(−a)−a] = L a.
```
This is the unique tilt making the mean of the total under the positive constraints zero, since summing under the exponential tilt has strictly monotone mean. Put μ_a=φ(a)/Φ(−a)−a for the mean of a N(−a,1) variable truncated to the positive half-line. Multiplying the joint density by exp(−a times the total) does not alter any law conditioned on a total of zero. If S is the sum of the k positive currents, its law under the zero-total condition is therefore that of a sum of k independent positive tilted normals, reweighted by
```
exp[−(S−L a)²/(2L)].
```
Mills expansion gives μ_a=1/a−2/a³+O(a^(-5)), and consequently a²=k/L−2+O(L/k). A positive tilted normal multiplied by a converges to Exp(1), with all fixed moments bounded by an exponential-tail bound from its density proportional to exp(−x−x²/(2a²)). Its variance times a² tends to 1. The independent triangular-array CLT consequently gives (S−La)/sqrt(L) asymptotically standard normal *before* reweighting. The reweighting denominator tends to 1/sqrt(2), so the centered sum stays O_P(sqrt L) under the conditioning.

Given S, the remaining coordinates are exactly Y_j=−S/L+G_j−bar G, with independent standard G_j and with the centered residual independent of S. Here S/L−a=O_P(1/sqrt L) and bar G has the same order. Since a/sqrt L→0 in the stated window, these shifts have vanishing size in the extreme coordinates a(G_j−a), *uniformly over all L positions*. The independent normal extreme process therefore transfers to the actual return currents. Explicitly L barΦ(a)→λ_c, and for each fixed y, barΦ(a+y/a)/barΦ(a)→exp(−y); independent triangular rare-event counts yield the marked Poisson rule. The limiting process has no atom at height zero, so the same small uniform shift preserves the count of positive returns in distribution.

For the constant, set t=k/L. The inverse Mills expansion above gives L barΦ(a)~[e/sqrt(2π)]k t^(-3/2)exp(−t/2). Inserting t=2log k−3loglog k+c+o(1) yields λ_c. The factor e is due to the constant −2 in a², so simply replacing the compensating mean by sqrt(k/L) misses a finite factor in the transition law.

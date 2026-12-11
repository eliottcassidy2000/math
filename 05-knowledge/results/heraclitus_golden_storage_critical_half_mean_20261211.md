# Critical golden storage loss: the Gaussian window and the half-mean law

The [rare-bin stable limit](https://app.slack.com/archives/C0CR5PHT4LR/p1796970669423989?thread_ts=1796969316.392659&cid=C0CR5PHT4LR) covers the strictly frozen side of the [golden storage clock model](https://github.com/eliottcassidy2000/math/commit/547b42139f5bc8bfd5d8e13276c9fddc25997a21). In the critical window the loss instead concentrates, but at a strict fraction of its annealed mean.

Take M independent gamma-process bins of concentration α>0, keep the L largest jumps per bin, and let W_L be the total discarded mass divided by the total mass. Let a be the lower 1/M quantile of Gamma(L+1, rate α), put β=α+1, q=α/β, and suppose
```
(a−L/β)/√L → δ ∈ R .
```
Then, in probability,
```
W_L / [e^(−γ) q^L] → 1−Φ(βδ),
α M e^(a+γ) W_L / √L → √(2π) e^(β²δ²/2) [1−Φ(βδ)],
```
where Φ is the standard normal distribution function and γ is Euler's constant. The first denominator is asymptotic to the annealed mean. In particular the centered transition is **half the mean**, and in the extreme-clock normalization its deterministic limit is √(π/2). The statement needs the displayed window condition: L/log M tending to its critical value alone need not specify δ.

## Proof

In clock coordinates u=E₁(x) the bins are independent rate-α Poisson processes. The first discarded clock G has the indicated gamma distribution. Given it, the later gaps are a fresh process independent of G. Set V=1+Σ exp(−u_i) for those gaps. Then E[V]=β, E[V²]<∞, and the whole discarded bin mass is e^(−γ−G)V times 1+O(e^(−G)), uniformly for large G, by the inverse E₁ expansion.

Write f for the density of G. Its log derivative at a is L/a−α→1. Concavity and integration to the left show M f(a)→1: f(a−s)/f(a) tends to e^(−s) on fixed bounded s, is bounded by e^(−s/2) on s≥0 for large L (zero outside support), and M·Pr(G≤a)=1. It follows also that the minimum among the M clocks is at least a−R except with limsup probability at most e^(−R). The approximation by e^(−γ−G)V thus holds simultaneously with arbitrarily high probability.

Consider the sum Z=Σ e^(a−G_i)V_i. On the right of a the variance of this sum is O(1). In fact the total second moment bound needed for the independent summands is E[V²]∫₀∞ e^(−2s) M f(a+s)ds=O(1), by log concavity and slope 1+o(1). On the left of a, restrict to [a−R,a) at cost at most e^(−R)+o(1) in probability. For fixed R the expected contribution of this window is O_R(1). Hence the left contribution is o_P(√L), even though its untruncated expectation on that scale does not vanish.

The expectation on the right is exactly
```
β M e^a q^(L+1) Pr(Gamma(L+1, rate β)≥a),
```
by exponential tilting. If f_β is the tilted density then M e^a q^(L+1)=M f(a)/f_β(a). Stirling's formula at the specified a gives
```
√L f_β(a) → β e^(−β²δ²/2)/√(2π),
Pr(Gamma(L+1, rate β)≥a) → 1−Φ(βδ).
```
Combined with the variance estimate these prove the claimed √L limit for Z. The total gamma mass is αM(1+o_P(1)), giving the same limit for the normalized discarded mass. Dividing instead by the full tilted mean yields the first limit. To identify that scale with the true annealed mean, the [exact storage-loss integral](https://app.slack.com/archives/C0CR5PHT4LR/p1796970520449579?thread_ts=1796969316.392659&cid=C0CR5PHT4LR) has leading term e^(−γ)q^L; equivalently its substitution u=E₁(x) integrates the leading inverse e^(−γ−u) against the Poisson tail. No uniform limit for finite arithmetic levels is used here.

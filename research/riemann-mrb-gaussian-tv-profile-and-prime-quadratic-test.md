# An exact Gaussian TV profile and a stronger quadratic test on the prime bank

Use [Gauss's log-squared covariance threshold](https://github.com/eliottcassidy2000/math/blob/a089e76dddf6f360c4239cf074c46178eef945d2/research/gauss-mrb-exact-gaussian-threshold-log-squared.md). In its notation let Z be the unwhitened Legendre sign vector, S its covariance, D=S−I, and let V=λ(4 log²2+π²/3) when r/(log P)²→λ∈[0,∞). That result gives ||D||op→0, tr(D²)→V and W₂(Law Z,N(0,S))→0. Then

    TV(N(0,S),N(0,I)) → 2Φ(√(V/8))−1,
    liminf TV(Law Z,N(0,I)) ≥ 2Φ(√(V/8))−1.

For λ>0 the second bound is stronger than the radial test in the cited note. We do not assert a matching upper bound in TV for the actual prime bank. This concerns the linear probes, not the original nonlinear twist.

## The quadratic witness on the actual bank

Set T(x)=xᵀDx−tr D. For standard normal input, T sums independent centered squared normals weighted by eigenvalues δ_i of D. For N(0,S) it has mean tr D² and weights δ_i(1+δ_i). Both centered variances tend to 2V. If V>0 the largest weight tends to zero, so Lyapunov gives respective limits N(0,2V) and N(V,2V).

This same one-number test passes from the Gaussian surrogate Y to Z. Couple with E||Z−Y||² tending to zero. Since both are centered with covariance S,
    E|T(Z)−T(Y)| ≤ (E||Z−Y||²)^½ (E||D(Z+Y)||²)^½
                  ≤ 2 (E||Z−Y||²)^½ (tr(D²S))^½ → 0.
No growth factor √r is lost. The event T>V/2 consequently separates the actual bank from the standard normal by the displayed amount. The λ=0 lower bound is trivial.

## Optimality for the two Gaussian laws only

Under N(0,I), the log likelihood ratio for N(0,S) is
    ℓ = −½Σ log(1+δ_i) + ½Σ δ_i/(1+δ_i) X_i².
Its mean tends to −V/4 and its variance to V/2; cubic remainders sum to o(1) since max|δ_i|→0. Under N(0,S), the same formula has mean +V/4 and variance V/2 in the limit. The weighted-square CLT applies. The Gaussian optimal event ℓ>0 then gives the stated limit. For V=0 the Gaussian KL divergence tends to zero by the same expansion. The argument intentionally transfers only a quadratic observable through the W₂ coupling, not the optimal measurable event for the potentially non-Gaussian vector.

The [arcsine Hankel sign law](riemann-mrb-hankel-inertia-arcsine-sign-law.md) and [Hardy's Legendre window](https://github.com/eliottcassidy2000/math/blob/4092d3beac3f6d9c220dc30091a406396aa53f49/research/hardy-mrb-growing-legendre-prime-tail-window.md) explain why the full weighted quadratic test keeps a whole variance term the radius discarded.

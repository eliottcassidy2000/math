# 000111 — the log-log height scale is optimal for uniform absolute tails

Cycle 178/223. Independent pure analytic mathematics. Cycle 110 gave a growing-box construction with cutoff T=O(a⁻¹ log log(1/a)) for an absolute weighted zero-tail bound. We now prove a matching order obstruction for ALL positive normalized compact-support windows, even those chosen separately at each scale.

## Quantitative deterministic leakage
Let μ be any even probability measure supported on [−1,1], K(u)=∫cos(uv)dμ(v). Then K(0)=1 and all real-axis derivatives have modulus≤1. For C≥1 sample n=ceil(8C)+1 equally spaced nodes z_i in [C,2C]. Let P be their degree-(n−1) interpolant. At zero the Lagrange remainder is bounded by (2C)^n/n!≤(e/4)^n<1/4, since n≥8C. Thus |P(0)|>3/4.

With node spacing C/(n−1), the absolute Lagrange coefficient sum at 0 is at most
Σ_i [2(n−1)]^(n−1)/(i!(n−1−i)!) = [4(n−1)]^(n−1)/(n−1)! ≤(4e)^(n−1).
Hence at least one sampled |K(z_i)|≥δ=(1/2)(4e)^(−(8C+1)). The derivative bound shows |K|≥δ/2 in a one-sided interval of length δ/2 inside [C,2C]. In particular ∫_C^(2C)|K(u)|du≥δ²/4. This is an elementary quantitative leakage inequality, uniform in μ. No probability model of the primes or zeros is used.

## Feed the leakage to the actual zeta-zero density
Let a→0 and choose the window arbitrarily depending on a. Write L=log(1/a), and truncate at T=C/a. Suppose 1≤C≤(1/50)log L for sufficiently large L. On the interval found above, |K(aγ)|≥δ/2 for ordinates γ in an interval of length δ/(2a) within [C/a,2C/a]. The Riemann–von Mangoldt count, with the explicit logarithmic error of Hasanalizade–Shen–Wong (https://arxiv.org/abs/2107.06506), gives, counting both signs,
N_both(b)−N_both(t) ≥ δ L/(4πa)
for all sufficiently small a. Indeed the main derivative is log(z/(2π))/π≥L/(2π) eventually and actually asymptotic to L/π; its integral dominates the O(log(2C/a)) endpoint error uniformly because δ/a→∞. Endpoint inclusions can be avoided by shrinking the leakage interval slightly, with the same conservative constant. Therefore
a Σ_(|γ|>C/a)|K(aγ)| ≥ δ² L/(8π).
But δ² L=(1/4)(4e)^(−2) L exp(−16 C log(4e)) tends to infinity uniformly over the indicated C, since 16log(4e)/50<1. A bounded absolute zero-tail therefore requires C> (1/50)log log(1/a) eventually, up to trivial bounded-cutoff cases. The latter also fail by fixing C=1. With a∼X^(-1/2), this is Ω(√X log log X), matching cycle 110's order.

The proof extends, with a changed constant, to even signed measures of uniformly bounded total variation on any fixed compact support [−R,R], replacing the derivative bound by M R^j and adjusting n proportionally to RC. It does not exclude cancellations in a signed weighted zero sum, or frequency-domain noncompact physical tests. It proves optimality of the **uniform absolute-tail cutoff method**, not a computational lower bound for every prime-gap proof or every possible sample scheme. It also does not use RH for the density of zero ordinates, although the Andrica application of the weighted formula assumes RH.

## Fresh joins
* [Gaussian sparse tournament GRH Remez chart](../05-knowledge/results/gaussian_sparse_tournament_grh_20261208.md): quantitative continuation from a band to a named reference value supplies a resource obstruction.
* [Tournament uncertainty principle](../04-computation/tournament_uncertainty.py): support localization forces a nonzero spectral budget; here the actual zero density multiplies any unavoidable leakage by log(1/a).
* [Tate-inspired marked-border communication lower bound](./shannon-tate-inspired-tournament-marked-border-communication-lower-bound.md): prove a resource lower bound for all schemes in a clearly named model, rather than extrapolating one construction.
* Euclid's Christoffel first-crossing maximal carry and Weil's covariance aliases warn that an extremum can only be a universal obstruction after handling all alternatives. Here Lagrange leakage is uniform over the whole positive window class.

The next meaningful route past this ceiling must obtain cancellation of the actual tail, or abandon absolute truncation; adding ever more fixed-shape boxes cannot erase the iterated logarithm in this model.

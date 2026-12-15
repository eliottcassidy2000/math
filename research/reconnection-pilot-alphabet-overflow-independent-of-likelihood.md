# Exact pilot alphabet overflow is asymptotically ancillary

The [exact alphabet window](https://github.com/eliottcassidy2000/math/blob/a46e2a23bbbe33e83108b3cd4ec322df6218e8fb/research/reconnection-pilot-exact-alphabet-occupancy-window.md) gives a nontrivial probability of overflow by one symbol under iid sampling. The [adaptive pilot likelihood proof](https://github.com/eliottcassidy2000/math/blob/4cef09ddc5fa4893b0e0b4e3af4287a530514a91/research/reconnection-adaptive-seen-set-critical-tv_20261215.md) gives a nonzero critical Gaussian advantage for detecting reinforcement. These two fluctuations are **asymptotically independent**. Overflow alone has asymptotically no detection advantage, even though the full pilot does.

Take q uniform labels and n/q→α>0 pilot draws, and total initial symmetric urn mass A/q^(3/2)→a>0. For each label write N_i for its occupancy. Let r→∞ satisfy q Pr(Poisson(n/q)=r)→θ∈(0,∞). Put Z=#{i:N_i=r}, and C=sum_i binom(N_i,2). The first-order full pilot log-likelihood term at the iid null is
```
G_q = q [C − binom(n,2)/q] / A.
```
Then (Z,G_q) converges under iid sampling to independent Poisson(θ) and N(0,v), with v=α²/(2a²). Under the reinforced sampler the limit is still independent, but the normal mean shifts to v. The same conclusions hold for the overflow indicator, which is 1_(Z>0) up to probability o(1), and for the rescaled optimal empirical loss in the [first-merged-occupancy window](https://github.com/eliottcassidy2000/math/blob/488854179b01470ee24fa8a51ccc4f92b5c773de/research/reconnection-finite-pilot-extreme-alphabet-poisson-loss.md), which differs from Z by o_P(1).

**Joint convergence.** Fix h specified distinct labels and condition on each receiving exactly r draws. The remaining vector is exactly iid multinomial occupancy with n−hr draws in q−h boxes, plus h deterministic occupancies r. Thus the collision count is h binom(r,2)+C' with C' the ordinary reduced pilot collision count. The normalized center differs from the original by O_h(r²/√q)=o(1), since r=O(log q) by Stirling and A is of order q^(3/2). Its centered limit is the same N(0,v) by the pilot collision CLT with n−hr and q−h; their limiting ratios are unchanged.

Consequently for every bounded nonnegative continuous f and fixed h,
```
E[(Z)_h f(G_q)] → θ^h E[f(N(0,v))],
```
by exchangeability and the exact specified-label occupation probability from the alphabet-window proof. For clarity, mixed factorial moments identify the joint law here: after weighting by f, normalize to a probability measure when the limiting denominator is nonzero, and its factorial moments converge to those of the Poisson law, which is moment-determinate. If the limiting denominator is zero the mixed event probabilities vanish. Taking bounded f then identifies the product limit. This does not rely on independent Poisson boxes.

**Transfer to the reinforced pilot.** The likelihood is exp(G_q−v/2+o_P(1)) under iid sampling and converges to a mean-one lognormal. Since the likelihoods have mean one, they are uniformly integrable and the usual expectation change of measure applies to the product limit. Its density tilt affects only the normal coordinate. The same argument transfers all o_P(1) statements from the iid model under contiguity.

In particular the exact-alphabet overflow rate tends to 1−exp(−θ) under *both* models, and even the entire rare count Z has TV tending to zero between them (point probabilities converge to the same discrete limit, and the distributions are tight). Conditioning on overflow or no overflow does not change the limiting full-pilot TV: in either case the conditional full likelihood converges to the same mean-one lognormal as without conditioning, and the limit is 2Φ(√v/2)−1. This separates a memory requirement that genuinely fluctuates from evidence for reinforcement. It concerns the full pilot at the specified critical scaling, not tail collisions, geometric descent, or actual prime statistics.

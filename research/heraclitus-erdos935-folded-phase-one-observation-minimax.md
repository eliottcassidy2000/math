# Exact minimax estimation from one folded-phase observation

In the [circular experiment for the folded Erdős #935 model](https://github.com/eliottcassidy2000/math/blob/c650c7cd02c11345de3806b3a94c97bd8b207fe3/research/heraclitus-erdos935-folded-phase-circle-deconvolution.md), the transformed relative distance is X=θ+Z modulo L, with phase θ unknown, L=log λ, and density k(z)=e^z/(λ−1) on [0,L). One sample is enough for a nontrivial, **exact minimax** phase estimate; this is not an estimate for #935 itself.

For geodesic absolute loss, put q=√λ and a=log[(λ+q)/2]. The optimal estimator is X−a modulo L, and its exact worst-phase expected loss is
```
log(2√λ/(1+√λ)).
```
For binary Fibonacci (λ the golden ratio), it is 0.11308394 in circular log units; the best randomized no-observation loss is L/4=0.12030296. For the different goal of landing within a specified radius ρ∈[0,L/2], an optimal estimate is X−(L−ρ) modulo L and the sharp worst-phase success probability is
```
λ(1−exp(−2ρ))/(λ−1).
```
With no data the analogous success probability is 2ρ/L. The calibration depends on the loss: the same fixed shift need not optimize all prescribed radii.

## Proof

A uniform prior for θ gives posterior Z=X−θ with density k regardless of X. A Bayes estimator with the resulting fixed correction is translation-equivariant and its risk is constant over θ. Thus its uniform-prior lower bound is also achieved in worst-case risk, including among randomized estimates.

For geodesic absolute loss, the derivative of the expected distance from a correction a, away from measure-zero seams, is twice the mass of the preceding half-circle minus one. For a∈[L/2,L] that mass is e^a(1−e^(−L/2))/(λ−1), strictly increasing. The preceding half-circle on [0,L/2] wraps through the seam, and its mass strictly decreases. The unique minimum is at the increasing half-circle root e^a=(λ+√λ)/2. Splitting the distance integral at a−L/2 and a gives
```
R(a)=2e^a(1−λ^(−1/2))/(λ−1) +L−a−1
```
for a in the upper half. At the minimizing correction the first term is 1, leaving L−a. A uniform guess has mean L/4, and no random guess can beat that worst-case value because it already is the uniform-prior lower bound.

For radius ρ, the winning event is any arc of length 2ρ under density k. The interval [L−2ρ,L) collects strictly maximal mass (for 0<ρ<L/2) because k increases on the chosen fundamental interval; an arc that crosses the seam replaces high-density mass by low-density mass. Its center gives the correction above. Haar symmetry proves the no-data optimum.

## More than one sample: a finite exact posterior

Given m samples x_i, the posterior density for θ is proportional to
```
exp(−mθ) · λ^#{i:x_i<θ}
```
on a fixed fundamental interval, ignoring a factor that depends only on the observations. Thus sorting the samples retains the entire posterior, and the maximum is attained just after one of the jumps at x_i. All posterior arc masses are finite sums of exponential integrals. This supplies exact finite likelihoods without assuming the normalized-distance observations are measurements of the actual powerful part of integers.

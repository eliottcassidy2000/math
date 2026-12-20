# The full-cube testing log-equivalent holds far below crossover

[Euler's subcritical result](https://github.com/eliottcassidy2000/math/blob/5d8a196219f8b80cbed3822d9a1a13db58da78da/research/euler-gilbreath-full-cube-subcritical-overlap.md) proves the normalized overlap tends to zero when τ=Q exp(−x)/a diverges, and gets a log-equivalent near the window. The retained paired Gaussian also gives a lower threshold-density bound, closing the log-equivalent throughout **x→∞, τ→∞**, even when √Q exp(−x) does not vanish.

In the full flip Gaussian model, use a²=8x=2λ/Q and denote by R the actual testing overlap divided by the sum of weighted component overlaps. Then
```
log R ∼ −2^(−1/3) K_H τ        as Q,x,τ→∞,
```
with the same constant K_H as in [the finite-critical crossover](https://github.com/eliottcassidy2000/math/blob/61ea2ea41616904eb2487434a62b2e62d9b771c9/research/gilbreath-full-cube-testing-overlap-crossover.md). This does not claim multiplicative equivalence to the tilt-mass ratio far below the window.

## A lower bound that survives a displaced saddle

Use the weighted-component tilt p=1/2+log(2)/(12x). Under the normalized true tilt write the log likelihood as M+√λ Z, where Z is the paired standard Gaussian independent of the lane-dependent center M. For the normalized comparison tilt similarly write M₀+√λ Z, with M₀ centered normal of variance 2λ; the mean is zero because this is the weighted-component saddle. The earlier lane coupling gives
```
E|M−M₀| ≤ C τ(1+a²)
```
with an absolute constant once p is near one half. Chebyshev for M₀ and Markov for the coupling displacement show that with probability at least 1/2,
```
|M| ≤ C' [sqrt(λ)+τ(1+a²)].
```
For the threshold kernel g_p=u↦exp(−pu) for u≥0, exp((1−p)u) otherwise, integrate just over u∈[−1,1], where it is bounded below by a positive constant. The conditional Gaussian density at such u is bounded below by a constant times λ^(−1/2) exp(−(|M|+1)²/(2λ)). Consequently
```
E_true g_p ≥ c₁ λ^(−1/2) exp(−C₁[1+τ²(1+a²)²/λ]).
```
The comparison expectation is asymptotic to (1/p+1/(1−p))/sqrt(6πλ); the upper bound of constant times λ^(−1/2) for the true expectation follows from its same paired Gaussian coordinate. Hence the log of the ratio of the threshold expectations is bounded in magnitude by O(1+τ²(1+a²)²/λ). Dividing by τ this tends to zero, since
```
τ(1+a²)²/λ = O(τ a²/Q)=O(a exp(−x))→0.
```
Finally log of the tilt-mass ratio is Q log(1−κ)∼−2^(−1/3)K_H τ by the one-lane calculation, giving the result.

The operative distinction is between ignoring a displacement in TV and showing its **log cost** is negligible: quadratic Gaussian damping costs little relative to the linear total rejection mass even if its displacement grows past a standard deviation. This mirrors the retained comparing coordinate in [the marked height atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), the shared baseline in [the two-read TV comparison](https://github.com/eliottcassidy2000/math/blob/18581d1ca937513ab0860779ff2da642a99226f2/research/euler-broadcast-two-read-star-tv-stability.md), and the separation of the paired marginal and conditional extra cost in [the intermediate dyadic bank](https://github.com/eliottcassidy2000/math/blob/1c366c7335076c857f2711211d841b1228c3665c/research/gilbreath-intermediate-dyadic-parity-bank-chi-square.md). This is inside the iterated Gaussian model and does not estimate actual primes.

# Optimal order cost of heterogeneous orientation imbalance

[Euler's heterogeneous maximum](https://github.com/eliottcassidy2000/math/blob/a977e1c0f8089b71d56d45091dbdc8e092b9d8a3/research/euler-gilbreath-heterogeneous-testing-equal-max.md) bounds the loss in [the unequal-weight testing crossover](https://github.com/eliottcassidy2000/math/blob/d58886267419e14cd69a90a51aa771e63e99d381/research/gilbreath-unequal-weight-testing-crossover.md) by an exponential penalty linear in the mean balance deficit. An entropy decomposition gives a simple coefficient 2/3, and a one-dimensional variational formula gives the exact best coefficient of that form. Which heterogeneous arrays approach it is also explicit.

Write y≥0 for a lane imbalance, b(y)=sech y and m(y)=−log(2 cosh(2y))+2y tanh y. Let d=1−mean b and Δ(y)=m(y)+log 2. The full normalized coefficient is exp(mean Δ/3)(1−d). Define
```
γ* = 1 − (1/3) max_(y≥0) Δ(y)/(1−sech y),
```
taking the ratio to be 0 at y=0. Then exactly
```
exp(mean(m)/3) mean(b) ≤ 2^(−1/3) exp(−γ* d),
```
and no larger universal coefficient γ works, even for arrays drawn from just two fixed orientation weights bounded away from zero and one.

## A simple rigorous penalty

Put u=tanh y. Let π=(1+u)/2 be the plus-orientation probability under the square-root tilt, and w the actual plus weight before tilting. Because m is E_π log of the original weight,
```
Δ = KL(Bernoulli(π) || Bernoulli(1/2)) − KL(Bernoulli(π) || Bernoulli(w)).
```
For u≥0 the first divergence starts at zero and has derivative artanh u. The balance deficit 1−sqrt(1−u²) likewise starts at zero but has derivative u/sqrt(1−u²). The latter dominates because artanh u = y ≤ sinh y = u/sqrt(1−u²). Subtracting the nonnegative second divergence gives Δ≤1−b. Hence γ*≥2/3, and even the nonlinear bound exp(mean(m)/3) mean b≤2^(−1/3)(1−d) exp(d/3) holds.

## Sharpness and the extremizing direction

The pointwise supremum bound gives mean Δ≤3(1−γ*)d, and log(1−d)≤−d gives the stated sharp linear penalty. For the converse, start with balanced lanes and replace a fraction η by one fixed imbalance y. Then d=η(1−b(y)), and
```
−log[2^(1/3) exp(mean(m)/3) mean b] / d
  → 1−Δ(y)/(3(1−b(y)))   as η↓0.
```
Taking the supremum choice of y proves sharpness. The ratio is continuous on the compactified half-line, tending to 0 at zero and log 2 at infinity. A finite y gives a value larger than log 2 (for example y=2, by direct evaluation), so the maximum is attained at an interior imbalance and the dilute construction uses only a fixed pair of prior weights. For a strictly positive d the additional log loss is at least −log(1−d)−d. A numerical scan suggests γ*≈0.74979 with y≈2.237, quoted only as a numerical estimate; the variational expression and sharpness do not depend on locating or proving uniqueness of the maximum.

The [finite calibration crossover](https://github.com/eliottcassidy2000/math/blob/12a0c591614867a0658937a2d06364d30ee0969a/research/gilbreath-calibrated-endpoint-critical-window.md) distinguishes the local mark from the global testing correction; the [exact soft-fold entropy shift](https://github.com/eliottcassidy2000/math/blob/61ea2ea41616904eb2487434a62b2e62d9b771c9/research/gilbreath-full-cube-testing-overlap-crossover.md) shows why the mean log weight enters; the [marked tensor comparison](https://github.com/eliottcassidy2000/math/blob/b018c57fe9d14b2ee18018de404ca1b42c4ee8d7/research/moonshine-general-open-leg-smith-via-chunk-transport.md) is an analogous reason to preserve lane-level choices rather than optimize only their pooled total. This is a Gaussian crossover optimization, not a prime estimate.

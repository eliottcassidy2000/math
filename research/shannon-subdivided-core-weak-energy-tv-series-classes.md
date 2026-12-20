# Small-energy total variation reads the series classes

In the [subdivided-core Gaussian window](https://github.com/eliottcassidy2000/math/blob/b9481fc5ebc4867a148231a70f7556125a3cc010/research/erdos-gilbreath-subdivided-core-parity-gaussian-window.md), let H be a fixed connected bridgeless core. Put t_e=T w_e with w_e≥0 and sum w_e=1. Two edges are in the same class if the restrictions of their sign coordinates to the cycle space are identical. Equivalently, distinct edges are in the same class iff together they form a cut-space vector (a two-edge cut). For a class D set w_D=sum_(e∈D) w_e. Then the limiting total variation satisfies, uniformly in the energy allocation w,
```
TV(T,w) = (T/4) E | Σ_D w_D (Z_D²−1) | + O_H(T^(3/2)),
```
where the Z_D are independent standard normals. This is a total-variation statement, not just the second-moment comparison, and it concerns the Gaussian limit as T tends to zero.

## Proof by the first surviving Gaussian term

The likelihood is e^(−T/2) E_σ exp(√T Σ_e σ_e √w_e Z_e), where σ is uniform in the cycle space. Nonbridge coordinates each have mean zero, so the linear term vanishes. The quadratic term averages σ_e σ_f, which is 1 iff the two sign coordinates coincide as functions of σ and 0 otherwise. It is therefore Σ_D (Σ_(e∈D)√w_e Z_e)^2. The class sums involve disjoint Gaussian variables, so they are independent normals with variance w_D. Expanding the prefactor subtracts T/2. The summed Taylor remainder is O_H(T^(3/2)) in L¹: each σ-linear sum is marginally standard normal for every allocation and its third absolute moment with weight exp(√T |Z|) is uniformly bounded for T≤1. Applying the reverse triangle inequality to the TV expectation completes the proof. If the core has bridges with positive total weight w_B, the first term instead is √(T w_B/(2π)) + O_H(T); their sign coordinates are constant 1 and all others have mean zero.

## Sharp allocations at leading order

With k classes, the leading coefficient is minimized by splitting the energy equally across classes and maximized by putting it in one class. The expected absolute weighted sum is convex in the weights and symmetric under permutations: average permutations for the minimum; express any weights as a mixture of the simplex vertices for the maximum. The extremes of the coefficient are
```
minimum: (k/2)^(k/2) exp(−k/2) / [k Γ(k/2)],
maximum: exp(−1/2) / sqrt(2π).
```
These follow by integrating the density of χ²_k on each side of its mean (the lower and upper deviations have the same expectation in absolute size). In a cycle there is just one class, so there is no allocation choice. In an r-path theta with r≥3 there are r separate classes. On three equal-energy paths the leading TV coefficient is sqrt(3/(2π)) exp(−3/2), compared with exp(−1/2)/sqrt(2π) on one path: their ratio is sqrt(3)/e, not the χ² ratio 1/3.

The [single-cycle Gaussian window](https://github.com/eliottcassidy2000/math/blob/95ae6bbe9c5c7a3aa81d4a919dcf792d394f8757/research/euler-cycle-parity-mixing-joint-gaussian-window.md), [zero-bias spanning test](https://github.com/eliottcassidy2000/math/blob/8e74392f1f613c8605c28793c7c2a268bfabf710/research/euler-gilbreath-fixed-hexagon-erasure-spanning-test.md), and [scalar modular clock](https://github.com/eliottcassidy2000/math/blob/9b360d49e541c7ffdffb63402baabe560b48f436/research/shannon-permutation-fence-cross-clock-parity-and-modular-mixing.md) use different observations: one series class, exact erasure of binary characters, and mixing at nonbinary frequencies, respectively. No consecutive-prime assertion is involved.

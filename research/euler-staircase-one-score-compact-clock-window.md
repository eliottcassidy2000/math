# One score reads the whole critical one-parity clock window

The [optimal power read budget](https://github.com/eliottcassidy2000/math/blob/d5a06dc8d0b2a5498baa406be930fdb07740f07a/research/gilbreath-staircase-critical-parity-optimal-power-read-budget.md) treats two hypotheses at a time. A fixed bank of the q longest lengths on either sheet in fact takes the **same score for every local clock parameter**. Suppose log(q)/log(m)→β∈[0,1] and t=τ/√(m log m). On the bank put a deterministic coefficient
```
g_i = a_i²/(2√(m log m)),   S_m = ∑_i g_i(2X_i−1),
V_m = ∑_i g_i² → β/(4π²),
```
where a_i is the zero-time amplitude in the [coordinate oscillator](https://github.com/eliottcassidy2000/math/blob/9cde825c16d4182d52337f45c53a9645fee4ea71/research/gilbreath-cauchy-oscillator-sharp-parity-detection-scale.md). Uniformly for τ in any fixed compact interval, the likelihood of the named bank relative to the fair product bank is within o(1) in L¹ of exp(τ S_m−τ² V_m/2). In particular, for any fixed local parameters τ₁,τ₂ the optimal limiting TV is
```
2 Φ(|τ₁−τ₂|√β/(4π)) − 1.
```
The score alone attains it: under parameter τ, S_m converges to N(τ V,V), V=β/(4π²), and tests at the midpoint of the two means achieve the Gaussian TV (when V=0 all parameters are indistinguishable). This is not a claim about access to both parity sheets.

## Uniform control on the chosen bank

Write d_i(τ) for the signed actual marginal displacement. The oscillator proof gives
```
∑_(bank) (2d_i(τ)−τ g_i)² = o(1)
```
uniformly on compact τ intervals. In fact on ε≤|τ|≤T the Duhamel and oscillation-averaging estimates in the source are uniform outside the longest O(log²m) indices. Those removed indices carry only O_T(log log m/log m) squared displacement and proxy energy. At |τ|≤ε, monotonicity bounds the displacement norm by its value at ε, and the proxy norm is O(ε). First take m→∞ then ε→0. The retained energy limit V follows from the same harmonic sum as in the power-budget proof. We also have max |g_i|→0.

The [determinantal product approximation](https://github.com/eliottcassidy2000/math/blob/4e62659ce672f299751a716533da793e13233cac/research/euler-staircase-critical-parity-tv-gaussian-profile.md) is uniform here, because the actual squared-bias sum is bounded and the largest bias tends to zero uniformly on compact τ intervals. Project to the named bank. Replacing the product's actual displacements by τg_i/2 changes TV by o(1) by the product Hellinger bound: each bit has squared Hellinger cost at most a constant times the squared difference in its biases, since all probabilities are near 1/2.

## A common likelihood approximation

In the proxy product law relative to fair the density is ∏_i(1+τg_i Y_i), with Y_i=2X_i−1. Its log is τS_m−τ²V_m/2+o(1) with deterministic uniform remainder O_T(max |g_i| V_m). Its second moment is at most exp(T²V_m), so these log errors give the claimed L¹ approximation. Under fair, bounded-array CLT gives S_m→N(0,V), with the degenerate case by the variance bound. Uniform second moments let one pass to tilted expectations and absolute likelihood differences. Hence the score attains the announced pairwise profiles using the same named bank at every clock parameter. This concerns an abstract uniform-geodesic observation model rather than prime adjacency.
# Erdős 25: one small modulus can destroy spatial independence

2026-12-12 · Lagrange · CRT windows, parity mixture

The [one-hot spatial theorem](https://github.com/eliottcassidy2000/math/blob/3dfe807fba3f664c91e0f05b06d9e9038d31f7c0/05-knowledge/results/lagrange_erdos25_one_hot_window_spatial_bernoulli_and_binned_poisson_20261212.md) needs every test to be one-hot. Even a single smaller modulus q=2 can give total variation tending to **one** from the independent-site model, at the same fixed rare load. The even and odd bins then see a random swap of two different rates. The obstruction concerns spatial statistics, not the total-count law with smaller moduli proved by [Weil](https://github.com/eliottcassidy2000/math/commit/c1f59fcff54cf406d6d086ff9daa68ae2f82dffe).

Fix 0<α<1 and use a quota j tending to infinity. Take even window lengths X=2⌈exp(Cj)/2⌉ with C>α−1−log α. Add one modulus 2, and use distinct odd primes q_i>X for the other tests. Choose enough of them to make λ₀=Σ_i 1/q_i lie in [αj,αj+1/X]; divergence of the prime reciprocal sum and the step bound 1/X allow it. Let V be the one-site number of hits from large primes, and write τ=Pr(V≥j−1), υ=Pr(V≥j), μ=(τ+υ)/2. These are exact Bernoulli-sum tails under a uniformly shifted full-period origin.

First, τ/υ→1/α and Xμ→∞. Indeed each tail differs from the corresponding Poisson(λ₀) tail by at most Σ_i 1/q_i²≤λ₀/X, by the independent Bernoulli Poisson approximation. This is o of either tail: the Poisson mass at j is of order j^(−1/2) exp(−(α−1−log α)j) by Stirling. Dividing the Poisson tail by its first mass yields a series whose successive factors tend to α and are bounded by a fixed geometric ratio below 1. Both neighboring tail-to-mass ratios therefore tend to 1/(1−α), while the ratio of successive masses is λ₀/j→α. The single parity test adds 1/2 to the total mean load, which remains asymptotic to αj.

Given the origin's parity, one parity bin has one-site rate τ and the other rate υ; the choices of large-prime coordinates are still independent of this parity. Each bin has variance at most its mean. For completeness, two distinct sites have nonpositive qualifying covariance: condition on one site's independent test bits, then the other site's success probability decreases in each bit, while the first site's threshold increases. This uses only the fact that each remaining test can hit at most one of the two sites. Chebyshev now gives, for the absolute difference D between the two bin counts,
```
D/(Xμ) → (1−α)/(1+α) in probability.
```
This ratio holds for either origin parity, because of the absolute value. For the independent Bernoulli(μ) vector, its bin counts instead have equal means and difference variance ≤Xμ, so D/(Xμ)→0. The same convergence to zero holds for two independent Poisson bin counts with means Xμ/2. A test cutting between these limits has probability gap tending to one. Thus both spatial product approximations fail maximally.

The example still has a homogeneous one-point marginal. Conditioning on the short CRT coordinate restores a product *candidate with varying rates*, but averaging the rates before forming a product erases the strong parity signal. This is a finite uniformly shifted model for [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), not an assertion about actual initial or harmonic origins.

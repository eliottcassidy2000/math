# The quadratic Pell phase-bank obstruction holds at every fixed deficit ratio

[Heraclitus's phase-bank theorem](https://github.com/eliottcassidy2000/math/blob/07ee727831693f7fb5b4098c32c36b5c79f6bbdd/research/heraclitus-erdos367-pell-phase-bank-optimal-flattening.md) proves an O(M^−2) uniform-bank upper bound and a matching lower bound at deficit ratio r<1/2. The lower bound actually holds for every fixed 0<r<1, without assuming that individual deficit Fourier coefficients are nonzero or bounded away from zero.

## An atomic collision bound is enough

Write D=P*λ, absorbing any positive fixed scalar, where P is the base-b tube profile and λ is the probability measure of deficit phases. Let p_x=λ({x}) and S=Σ_x p_x². Here S>0. Let μ be any positive probability measure on at most M points, and put ν=λ*μ. If μ puts mass u_i at t_i, every product weight p_x u_i contributes to the mass at x+t_i. When several positions coincide, squaring the combined weights only adds positive cross terms. Hence
```
Σ_y ν({y})² ≥ S Σ_i u_i² ≥ S/M .
```
This remains true if λ has an additional continuous component; the proof uses just its atoms.

Apply the nonnegative Fejér kernel of degree L **to ν**, not to μ. In its ν×ν integral, the diagonal atoms contribute at least (L+1)S/M and all other terms are nonnegative. Thus
```
Σ_(0<|k|≤L) (1−|k|/(L+1)) |ν̂(k)|² ≥ (L+1)S/M−1 .
```
With L=ceil(2M/S), the right side is at least one. The [exact two-ridge tube coefficient](https://github.com/eliottcassidy2000/math/blob/394c41f4f62ebe58f974608705ecb705c75d279b/research/heraclitus-erdos367-two-incommensurate-cantor-quota-ridges.md) gives |P̂(k)|≥c_b/(1+k²), so Parseval yields
```
||D*μ−D̄||∞ ≥ ||P*ν−P̄||₂ ≥ c_b/(1+L²) ≥ c_b S²/(10M²).
```
Conversely, the M evenly spaced translations retain only frequencies divisible by M. The absolute sum of those coefficients is O_b(M^−2), since |λ̂|≤1. This establishes the best order Θ(M^−2) for every fixed deficit law with a positive atom. It does not compare a growing menu with the original finite-label coupling.

In this bound, S is the collision mass of the *phase law*, not the number of retained deficit levels. Actual Pell prefactors can include the tube weighting j^κ: in the [Cantor quota formula](https://github.com/eliottcassidy2000/math/blob/da385f7095791beffaf102e3d00318eef8328f85/research/hardy-erdos367-cantor-quota-log-periodic-gumbel.md), use probabilities proportional to r^(j−1)j^κ before identifying coinciding phases. The bound applies both to that law and the pure geometric convention. For example, for the geometric probabilities S≥(1−r)/(1+r), since collisions can only increase S. For the tube-weighted version, before collisions the squared mass is asymptotic as r↑1 to
```
 (1−r) Γ(2κ+1) / [2^(2κ+1) Γ(κ+1)²].
```
This follows by the ordinary Riemann sums εΣ(εj)^a e^(−εj)→Γ(a+1) with ε=−log r. The displayed lower bound can therefore deteriorate at worst quadratically in 1−r, in the normalization P*λ. No uniform matching dependence on r is asserted.

A simple diagnostic is λ=(δ_0+δ_(1/2))/2: all odd Fourier coefficients vanish, but its collision mass is 1/2. Taking μ equally spaced at angles j/(2M) for 0≤j<M even makes λ*μ exactly the uniform **2M-point** bank, not the continuous uniform law. The lower bound and the surviving harmonic are compatible with exact zeros at whole families of frequencies.

## Atlas echoes

The [continuous Collatz phase inverse](https://github.com/eliottcassidy2000/math/blob/1dd714eaf48755c91068c5765c07fd8876daf234/research/hardy-collatz-escape-phase-mellin-inverse-dictionary.md) recovers a different weighted phase law through a kernel without missing modes. The [balanced Pascal seam](https://github.com/eliottcassidy2000/abstract-structures/blob/d8d30aedd884c7b2df6fd6df5f8187edcdd1c100/abstract-concepts/repeated-pascal-seam-balanced-best-baseline.md) shows why coincident signatures cannot simply be counted once: its parity cost changes, while coincident phase atoms here increase collision mass. The [Riesel guard topology](https://github.com/eliottcassidy2000/abstract-structures/blob/ab6c700142d1782a500a70a3782e4b7bfc752cc1/abstract-concepts/riesel-guard-coverage-one-sided-topology-and-towers.md) likewise distinguishes retaining physical labels from forgetting them in a quotient; here the Fejér argument survives forgetting them only because its diagonal contribution can increase. This is the marked varying-ratio Pell model, not a product bound for #367.

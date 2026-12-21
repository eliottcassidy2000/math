# Positive Cantor phase banks have quadratic residual at every deficit ratio

[Heraclitus's finite phase-bank theorem](https://github.com/eliottcassidy2000/math/blob/07ee727831693f7fb5b4098c32c36b5c79f6bbdd/research/heraclitus-erdos367-pell-phase-bank-optimal-flattening.md) gives an O(M⁻²) upper bound and a matching lower bound when one phase atom dominates. The restriction on the deficit ratio is unnecessary: apply the Fejér test **after** the phase bank and the quota phase measure are convolved. Their atomic collisions survive all possible cancellations of individual Fourier coefficients.

## Collision bound

Let P be a real continuous periodic kernel with c/(1+k²)≤|P̂(k)|≤C/(1+k²) for k≠0. Let λ be any probability measure on the circle with positive atomic collision mass
```
σ = Σ_x λ({x})² > 0.
```
For any positive probability bank μ supported on at most M phases, write ν=λ*μ. Positivity and the collision event in which both independent λ samples agree and both independent μ samples agree give
```
Σ_x ν({x})² ≥ σ Σ_x μ({x})² ≥ σ/M.
```
Coincident sums can only increase the mass. This also works if λ has a nonatomic part.

The nonnegative Fejér kernel F_K has diagonal value K+1 and Fourier weights (1−|k|/(K+1)) for |k|≤K. Hence
```
Σ_(|k|≤K) (1−|k|/(K+1)) |ν̂(k)|²
 = ∫ F_K(x−y) ν(dx)ν(dy) ≥ (K+1)σ/M.
```
Choose K=ceil(2M/σ)−1. Subtract the k=0 term 1; the remaining unweighted squared Fourier sum is at least one. Parseval then gives
```
||P*λ*μ − ∫P||_∞ ≥ c/(1+K²) ≥ (c/5)(σ/M)².
```
Here K≤2M/σ and M/σ≥1. In the other direction, equally spaced μ leaves only frequencies k divisible by M; summing their absolute Fourier bounds gives Cπ²/(3M²). Thus the optimum is Θ_λ,P(M⁻²) for **every** fixed λ with an atom. No harmonic of λ had to be nonzero individually. The original pure-point obstruction to exact flattening follows as a special case, quantitatively.

## Apply the actual tube weights

In the [Cantor quota prefactor](https://github.com/eliottcassidy2000/math/blob/da385f7095791beffaf102e3d00318eef8328f85/research/hardy-erdos367-cantor-quota-log-periodic-gumbel.md), the phase at log_b(j)/ν is weighted by **j^κ r^(j−1)** with κ=δ/ν (δ=1−log_b 2); the j^κ is the tube-volume factor. Normalize these weights to probability and merge phase coincidences. The kernel from the tube formula is b^(δ{θ})[1+(b−2)b^(−{θ})]. Its nonzero k-th coefficient is
```
((b−2)/2) [1/(δ ln b−2πik) − 1/((δ−1) ln b−2πik)],
```
so it satisfies the required two-sided 1/(1+k²) estimate. Taking κ=0 also covers the purely geometric weighting. Even without merging, the collision mass is at least
```
(Σ_{j≥1} j^(2κ) r^(2j−2)) / (Σ_{j≥1} j^κ r^(j−1))².
```
There is always positive collision mass for 0<r<1, with no restriction r<1/2. Therefore every fixed geometric deficit ratio has quadratic optimal residual. The same order holds for the centered logarithmic Gumbel correction, since the positive kernel has upper and lower bounds independent of μ. For fixed κ as r↑1, the displayed collision lower bound is asymptotic to
```
(1−r) Γ(2κ+1)/(2^(2κ+1) Γ(κ+1)²),
```
by the Riemann sums at scale −ln r. This gives an explicit lower bound of order (1−r)²/M² for the normalized residual near r=1, but does not claim a sharp joint limit there. The argument is for the limiting prefactor at each fixed bank size, not an exchange of M→∞ with the arithmetic coupling or any bound for unrestricted Erdős #367.

## Exact arithmetic alias correction to the collision constant

The geometric-only collision argument was also found independently by [Euclid](https://github.com/eliottcassidy2000/math/blob/c104c131c9b1f17bef1a7cdbbc2bf3bc3e5179f2/research/euclid-erdos367-pell-phase-bank-all-deficit-ratios.md). For the actual tube-weighted law, the atomic collision mass itself can be computed, including phase aliases.

Let a=b^ν and t=−ln r. If no positive integer power of a is rational, the phases are all distinct, so the square-sum lower bound above is exact. Otherwise let h≥1 be the least positive integer with a^h rational and write a^h=A/B reduced, A>B≥1. The integers e with a^e rational form the subgroup hℤ. Two indices have the same phase exactly when their ratio is a power of A/B. For the off-diagonal pairs with ratio (A/B)^ℓ, coprimality gives indices (A^ℓ n,B^ℓ n), n≥1. With Z=Σ_{j≥1} j^κ exp(−tj), this yields the exact formula
```
σ = Z^(−2) [
  Σ_{n≥1} n^(2κ) exp(−2tn)
  + 2 Σ_{ℓ≥1} (AB)^(κℓ) Σ_{n≥1} n^(2κ) exp(−t(A^ℓ+B^ℓ)n)
].
```
Consequently
```
lim_{r↑1} σ/(1−r)
 = Γ(2κ+1)/Γ(κ+1)^2 ·
   [2^(−2κ−1) + 2 Σ_{ℓ≥1} (AB)^(κℓ)/(A^ℓ+B^ℓ)^(2κ+1)].
```
Omit the off-diagonal sum in the nonresonant case. Each inner sum is an ordinary Riemann sum. Domination for exchanging it with the outer sum follows from Σ n^(2κ)exp(−xn)≤Cκ x^(−2κ−1) for x>0: bound n^(2κ)exp(−xn/2) by Cκ x^(−2κ) and use the geometric series for the remaining half. The resulting outer majorant decays at least as A^(−ℓ)(B/A)^(κℓ). Thus resonance strictly increases the leading collision constant, although it does not change the inverse-square exponent at fixed deficit ratio. For example, for b=3 and ν=1, the aliases are exactly j↔3^ℓj and the correction has A=3, B=1. This is a collision constant for the lower guarantee, not the exact optimal flattening prefactor.

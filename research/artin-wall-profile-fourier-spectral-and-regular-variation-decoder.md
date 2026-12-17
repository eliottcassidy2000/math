# A Fourier decoder for finite and power-law Artin wall profiles

The [cumulant inverse law](https://github.com/eliottcassidy2000/math/blob/2031fbd9415d6da595c5c336097b4246a933f0fc/research/artin-wall-limit-law-identifies-short-strip-weights.md) recovers every surviving strip weight from the symmetrized law. High frequencies give independent exact reads: they isolate the Gaussian variance for every square-summable profile, resolve a finite profile as a finite spectrum, and measure the bulk counting exponent of a power-law tail.

Write Y=σG+Σ a_i X_i as in the profile law, X=(U²−1/3)/s₀ with U uniform on [0,1] and s₀=2/√45. Put b_i=a_i/s₀ and let ψ be the characteristic function of Y−Y′. With
```
F(x)=∫₀¹ exp(ixu²) du,     K(x)=−log|F(x)|²,
−log ψ(t)=σ²t² + Σ K(b_i |t|).
```
Here ψ(t) is strictly positive at every finite real t. For x>0 the imaginary part of F(x) is proportional to ∫₀ˣ sin(v)/√v dv, which is positive: each negative half-period, even in part, has smaller magnitude than its preceding positive half-period. Thus K is continuous. Taylor expansion at zero gives K=O(x²), and the leading Fresnel term gives K=log x+O(1) at infinity. In particular K(x)≤C x² globally and K(x)/x²→0. Dominated convergence in the square-summable sequence proves, with no separation assumption,
```
σ² = lim_(t→∞) [−log ψ(t)]/t² .
```

## Finite spectrum

Suppose there are exactly m positive weights. For t>0, the uncentered Fresnel factor satisfies
```
F(x) = (√π/2) e^(iπ/4) x^(−1/2) + e^(ix)/(2ix) + O(x^(−2)).
```
Subtract the integral from 1 to infinity from the complete Fresnel integral; one integration by parts gives the endpoint term and a second bounds the remainder. Let A=√π/2. Then
```
D(t)=exp(σ²t²) ψ(t)
     = C t^(−m) [1+t^(−1/2) Σ cos(b_i t−3π/4)/(A√b_i) + O(t^(−1))],
C = (π/4)^m / ∏ b_i.
```
The log-log slope gives m and t^m D(t) gives C. The scaled residual √t(t^mD(t)/C−1) is a trigonometric polynomial plus an O(t⁻¹/²) remainder. Its Cesàro Fourier coefficient at any ω>0 is zero unless ω is a strip weight b; at ω=b it is e^(−3πi/4) times the multiplicity divided by 2A√b. This makes the multiplicity visible as an amplitude, without extracting moment cumulants. It is an exact spectral limit, not a noise-stability guarantee: removal of the Gaussian factor can magnify finite-frequency error.

## Infinite power-law tail

Let N(u)=#{i:b_i≥u}∼C₀u^(−α) as u↓0, where 0<α<2. Then
```
−log ψ(t)−σ²t²
  ∼ C₀ α |t|^α ∫₀^∞ K(x) x^(−α−1) dx.
```
The constant is finite and strictly positive. Indeed the rescaled counting measures |t|^(−α)Σδ_(|t|b_i) converge on compact subintervals of (0,∞) to C₀α x^(−α−1)dx by their tail counts. The bound N(u)≤C u^(−α) and K(x)=O(x²) control the lower truncation by O(ε^(2−α)). The upper truncation is O(M^(−α)log M) by summation of the tail counts against log x+O(1). Sending ε↓0 and M↑∞ completes the limit. On this power-law class the growth exponent decodes α and the coefficient decodes C₀. This does not assert a Tauberian converse for an arbitrary profile or any reconstruction of the arithmetic Artin input.

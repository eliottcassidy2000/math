# The twin transfer has a discrete moment parity law

2026-12-12. [Euler's cubic resultant](https://app.slack.com/archives/C0CR5PHT4LR/p1797053835922979) compresses the whole finite determinant into three transfer coordinates. An independent coefficient read gives an exact parity law for each moment and the first genuinely odd finite correction to the nonlinear determinant loss.

Keep the [spectral interpolation notation](kaczynski_twin_antipodal_interpolation_two_scale_determinant_20261212.md): n=2m with m odd, p=s(1−s), and D_(n,t)(s) the log determinant gap from the twin and antipodal endpoints. Write f(t)=t⁵(tan t+tanh t). Then
```
 D_(n,t)(s)
   = 2pt²/n + 4pt³(tan t−tanh t)/n²
     + 8[(3p²−2p/3) f(t) − (p²+2p/3)t f'(t)]/n⁴
     + t⁶(480p+540p²+20p³)/(3n⁵)
     + O(p/n⁶).
```
Uniform in 0≤s≤1 and |t|≤1. There is **no n⁻³ term**. The n⁻⁵ term is entirely the sixth moment, although the even n⁻⁴ term needs every nonlinear odd moment index.

## Exact moment denominator parity

For fixed j let g_j(q)=1−μ_+^(2j)−μ_-^(2j), where μ_++μ_-=1 and μ_+μ_-=q. It is a polynomial of degree at most j with zero constant term (Newton's two-root recurrence). For odd m>j the absolute 2j-moment gap is a polynomial in 1/m with possible degrees
```
                   2,4,…,2j−2,  and 2j−1 .
```
Indeed use the full m-point grid θ=(2k+1)π/(2m): it accounts for both signs of each Fourier plane, and its central θ=π/2 contributes zero. A q^r monomial in g_j(p sin²θ) gives p^r cos^(2j)θ/sin^(2j−2r)θ, times m^(−2j). Expanding (1−sin²θ)^j produces two kinds of grid sums. A negative power csc^(2a) has full grid sum polynomial in m², of degree at most a and no constant term. To see this, express that power as a linear combination of odd derivatives of cot of orders 1,3,…,2a−1 (differentiate twice to raise the highest even pole by two). Sum using the differentiated cotangent multiplication identity at x=π/(2m); each term picks up an even power of m. A nonnegative power sin^(2a), with a≤j<m, sums to m binom(2a,a)/4^a by vanishing of the nonzero Fourier frequencies. These are all the terms, yielding the asserted parity. In particular every higher odd denominator records the constant Fourier component of a *nonnegative* power, not a pole term.

## The sixth moment supplies the n⁻⁵ term exactly

The sixth bracket is 6q−9q²+2q³. On the positive half of the odd grid, for m≥5 odd,
```
 Σ cos⁶θ/sin⁴θ = (2m⁴−14m²+15m)/12,
 Σ cos⁶θ/sin²θ = (8m²−15m)/16,
 Σ cos⁶θ         = 5m/32.
```
These follow from expansion in sin²θ, using the full-grid sums Σcsc²=m² and Σcsc⁴=(m⁴+2m²)/3. The latter follows, for example, from cot'''=4csc²−6csc⁴ and the grid identity above. Halve the full grid after subtracting the central term when needed. Therefore at every odd m≥5,
```
 Δ₆ = 8p/n² −(224p+144p²)/n⁴ +(480p+540p²+20p³)/n⁵ .
```

## The fourth-order correction, including a uniform error bound

For a positive odd frequency ℓ<m let θ=πℓ/n, v=2/(πℓ), and λ=v θcotθ. For j≥2 the coefficient expansion is, uniformly in θ∈[0,π/2] and 0≤p≤1/4,
```
 λ^(2j)g_j(p sin²θ)
  = v^(2j) [ 2j p θ²
      + j((3−2j)p²−(2+4j)p/3) θ⁴
      + O(j³ p θ⁶) ].
```
Indeed μ_-=q+q²+O(q³) uniformly on [0,1/4]; binomial Taylor gives g_j(q)=2j q+j(3−2j)q²+O(j³q³). Also (θcotθ)^(2j)=1−(2j/3)θ²+O(j²θ⁴), by Taylor and the uniform second derivative bound for (1−d)^(2j) as a function of d∈[0,1]. Multiplying gives the display.

For the determinant indices j≥5, the θ⁶ remainder sums to O(p/n⁶): Σ_(ℓ odd) ℓ⁶ v^(2j)=O((2/π)^(2j)) there, and the polynomial j factors are harmless in the determinant series at |t|≤1. Extending the θ² and θ⁴ main sums from ℓ<m to all odd ℓ costs O(p/n⁹) for these indices by an integral power-tail bound. The j=3 remainder instead is handled by the exact formula above, including its n⁻⁵ term. The j=1 term is exactly 2pt²/n.

It remains to sum the θ⁴ terms for all odd j≥3. Put U(t)=Σ_(ℓ odd) ℓ⁴ Σ_(j odd≥3)(t²v²)^j. Then Σ j times the summand is tU'(t)/2. Since ℓ⁴v⁴=16/π⁴, the cosine and hyperbolic cosine products give U(t)=4 f(t)/π⁴. The θ⁴ coefficient is 2π⁴[(3p²−2p/3)U−(p²+2p/3)tU'], giving the displayed formula. All listed asymptotic constants come from actual finite spectral reads, not the Hamilton polynomial.

## Archive draws

- [Additive cellular clock rigidity](https://github.com/eliottcassidy2000/math/commit/eb6fb57007f1d1c40580934e19701cf00afd0a35): separate parity classes before comparing orders.
- [Adjacent-edit chord kernel](https://github.com/eliottcassidy2000/math/commit/83669af94d47f3d1ac76cd2bb5cbd50b6ce1a5d3): preserve the exact finite angular grid instead of replacing it by its limiting density.
- [LRC Euler–Maclaurin avatar](https://github.com/eliottcassidy2000/math/commit/6ebd7135d957f9d66dbf0ed9f8cd2411abf273b4): distinguish the finite remainder from the continuous regularization.

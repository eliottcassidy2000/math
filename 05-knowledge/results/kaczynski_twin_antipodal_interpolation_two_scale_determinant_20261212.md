# Exact two-scale determinant loss between the even carousel twins

2026-12-12. Continue [Euler's two-sheet spectral interpolation](https://app.slack.com/archives/C0CR5PHT4LR/p1797053624264449) and its [corrected first-moment loss](https://app.slack.com/archives/C0CR5PHT4LR/p1797053628891849). For n=2m, m odd, put the twin and antipodal balanced maximizers in their optimal 2n-edit alignment. Let A_s be their convex interpolation and p=s(1−s). For the normalized matrices A_s/n, let D_(n,t)(s) be the log-determinant gap from either endpoint. Then
```
 D_(n,t)(s) = 2p t²/n + 4p t³(tan(t)−tanh(t))/n² + o(p/n²),
```
uniformly in s∈[0,1] and |t|≤1, interpreting the endpoint quotient by continuity. The sixth absolute moment gap is (8+o(1))p/n², whereas the second moment is exactly 2p/n. This concerns the spectral determinant only, not the separate Hamilton-path ordering of the two extremizers.

## Repeated sheet eigenvalues reduce to a scalar split

In the positive Fourier planes indexed by odd ℓ<m, set θ=πℓ/n, λ=cot(θ)/m and q=p sin²θ. The two eigenvalue fractions μ_± have sum 1 and product q. They are (1±sqrt(1−4q))/2. For each integer j≥1 the absolute moment gap is therefore
```
                   Δ_(2j) = 2 Σ_ℓ λ^(2j) [1−μ_+^(2j)−μ_-^(2j)] .
```
For j=1 the bracket is 2q and the sum of cos²θ over these ℓ is m/4. This gives Δ₂=2p/n directly. For every fixed j≥2, as n tends to infinity,
```
        (n²/p) Δ_(2j) → 4j π² Σ_(ℓ odd≥1) ℓ² (2/(πℓ))^(2j).
```
Indeed the bracket is 2j q+O_j(q²), and for fixed ℓ this gives the termwise limit uniformly over s. It is bounded by 4j q: drop the negative power of μ_- and use 1−(1−μ_-)^(2j)≤2j μ_- with μ_-≤2q. Also λ≤2/(πℓ) and n²sin²θ≤π²ℓ², giving the summable dominating bound. At j=3 the odd fourth-power series is π⁴/96, producing 8.

The determinant gap is Σ_(j odd) t^(2j) Δ_(2j)/j. For j≥3 the same domination is summable also in j, uniformly for |t|≤1. Write v_ℓ=2/(πℓ). The coefficient of p/n² is
```
    4π² Σ_(ℓ odd) ℓ² (t² v_ℓ²)^3/[1−(t²v_ℓ²)^2]
        = 16t⁶ Σ_(ℓ odd) v_ℓ⁴/(1−t⁴ v_ℓ⁴)
        = 4t³(tan(t)−tanh(t)).
```
The last equality follows by subtracting the derivatives of the classical product formulas for cosh(t) and cos(t). Thus the first and all higher determinant terms seen along the same geometric move have different exact scales.

As a finite check the fourth gap has the particularly simple expression
```
                Δ₄ = [2p(2m−3)−3p²/4]/m³ .
```
Here the bracket is 4q−2q². On the positive half of the odd-angle grid, Σ cos⁴θ/sin²θ=m(2m−3)/4 and Σ cos⁴θ=3m/16. The first identity follows by expanding cos⁴θ/sin²θ into csc²θ−2+sin²θ and summing csc² on the full grid by differentiating the cotangent multiplication identity. This yields the stated finite check without any numerical fit.

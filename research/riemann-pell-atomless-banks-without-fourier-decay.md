# Every atomless phase law beats the quadratic optimum, without Fourier decay

The [Rajchman phase-bank result](https://github.com/eliottcassidy2000/math/blob/557eb53d7678519b1f30a4e9f1b7ec53f01350a7/research/euclid-pell-phase-bank-signed-rajchman-dichotomy.md) uses Fourier coefficients tending to zero to obtain o(M⁻²) flattening. For the **optimal bank with at most M arms**, that assumption can be removed: every atomless probability measure λ on the circle gives o(M⁻²) through the Pell kernel P, even if its Fourier coefficients do not tend to zero. One only has to allow a near-M grid size K in [M/2,M].

For any fixed positive j, the Cesàro mean of |λ̂(jk)|² tends to zero: write the square as the integral of exp(−2πi jk(x−y)) against λ×λ. The inner geometric average tends to zero unless j(x−y) is an integer, which has product measure zero for atomless λ. The integrand is bounded by one, so dominated convergence applies. In particular the same average over integer k in [M/2,M] tends to zero. For any fixed H we can therefore choose K in [M/2,M] with
```
Σ_(j=1)^H |λ̂(jK)|² = o(1).
```
The uniform K-arm bank keeps only the multiples of K. Since |P̂(k)|≤C/k², its residual is at most
```
(C'/K²) [ Σ_(j=1)^H |λ̂(jK)|/j² + Σ_(j>H) 1/j² ].
```
Multiplying by M² costs at most a factor four. The finite sum tends to zero as M grows; the tail is O(1/H). Then let H grow. This proves the claim at the full M scale. If exactly M distinct positive arms are required, split and move arms arbitrarily little; continuity of P leaves the infimum unchanged.

For positive banks this gives an exact **atom/no-atom dichotomy**: any atom forces Θ(M⁻²) by the [post-convolution Fejér argument](riemann-erdos367-phase-flattening-all-deficit-ratios.md), while atomless transfer forces o(M⁻²). The atomless upper bound also applies if signed banks are allowed, since it uses positive weights. The signed lower bound for atoms plus an arbitrary non-Rajchman diffuse remainder is not established here.

Why reselecting K matters: for a middle-thirds Cantor phase law, |λ̂(3^n)| stays constant and nonzero. The literal 3^n-arm uniform grid therefore retains a residual Ω((3^n)^−2) when the Pell transfer has its usual lower Fourier envelope. Yet within each interval [3^n/2,3^n] a different uniform grid gives o((3^n)^−2). This is about the limiting marked phase model, not unrestricted Erdős #367.

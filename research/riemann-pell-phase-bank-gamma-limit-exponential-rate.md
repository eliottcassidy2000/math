# In the near-unit deficit limit, Pell phase flattening has an exact exponential rate

For each fixed deficit ratio r<1, the [positive phase-bank optimum](riemann-erdos367-phase-flattening-all-deficit-ratios.md) is quadratic in 1/M. If r tends to one **first**, the centered phase kernel instead has a sharp exponential phase-bank rate. This complementary limit uses the [tube weights](https://github.com/eliottcassidy2000/math/blob/ef4ada70bb6818dc2c8f42f860f086da0d01ebbd/research/weil-erdos367-pell-phase-bank-all-deficit-ratios.md) proportional to r^(j−1)j^κ; κ=0 is the plain geometric bank. Take κ≥0 and fix the Cantor base b₀>2 and phase exponent ν>0.

Write ε=1−r. Under the normalized tube weights, εj converges to a Gamma(κ+1,1) variable G by the usual Riemann sum, with density x^κ exp(−x)/Γ(κ+1). Translate the circle phase by log(ε)/(ν log b₀) to retain a limit: the limiting phase law Λ is log(G)/(ν log b₀) modulo one. This convergence follows from bounded continuous tests on the circle, first away from the zero-height tail. The phase-transfer kernel P is continuous and its Fourier coefficients satisfy |P̂(k)|≍k^−2 for k≠0, so the translated convolutions converge uniformly in phase (use uniform continuity of P and a finite phase net).

For t_k=2πk/(ν log b₀),
```
Λ̂(k) = Γ(κ+1−i t_k)/Γ(κ+1).
```
Stirling on a fixed vertical line gives
```
|(P*Λ)̂(k)| ≍ k^(κ−3/2) exp(−c k),   c=π²/(ν log b₀), k≥1.
```
The equally spaced M-arm bank kills all frequencies except multiples of M, yielding uniform error O(M^(κ−3/2) exp(−cM)) in the limiting kernel.

For a lower bound, let μ be any positive probability bank on at most M points. Its (M+1)×(M+1) Toeplitz matrix with entries μ̂(i−j), 0≤i,j≤M, is a Gram matrix of rank ≤M. The diagonal is one, so strict diagonal dominance would make it nonsingular if every |μ̂(k)| for 1≤k≤M were smaller than 1/M. Thus one such frequency has magnitude at least 1/M. Since the Gamma factor has no zeros and k^(κ−3/2) exp(−c k) is eventually decreasing, the minimum transfer magnitude in this range is bounded below by a constant times M^(κ−3/2) exp(−cM). The supremum error is at least the magnitude of the one surviving coefficient. Hence the best error is at least a constant times M^(κ−5/2) exp(−cM).

Together these give the exact exponent: **M⁻¹ log(best error) → −π²/(ν log b₀)** for the Gamma-limit phase kernel. The last section also matches the polynomial factors. There is no contradiction with the fixed-r quadratic result: the collision mass dissipates in the r→1 limit, which is taken before M grows. No joint interchange of limits or unrestricted Erdős #367 claim is made.

## Sharpening: the polynomial prefactor also matches

Use the full diagonal-dominance inequality, not the maximum entry estimate. Since the Gram matrix is singular, a row has off-diagonal absolute sum at least 1. Each difference k can occur at most twice in that row; hence Σ_(k=1)^M |μ̂(k)|≥1/2. If E is the supremum error of the bank and D=P*Λ, then |μ̂(k)|≤E/|D̂(k)|. Therefore
```
E ≥ [2 Σ_(k=1)^M |D̂(k)|^(−1)]^(−1).
```
The reciprocals grow geometrically up to a polynomial factor, so the sum is O(M^(3/2−κ) exp(cM)), bounded by a constant times its last term. This yields the matching **Θ(M^(κ−3/2) exp(−cM))** optimum for the limiting kernel, not just its exponential rate.

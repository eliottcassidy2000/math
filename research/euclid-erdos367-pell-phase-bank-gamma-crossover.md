# When the marked Pell phase bank crosses from quadratic to exponential

This continues [the fixed-ratio phase bank](https://github.com/eliottcassidy2000/math/blob/c104c131c9b1f17bef1a7cdbbc2bf3bc3e5179f2/research/euclid-erdos367-pell-phase-bank-all-deficit-ratios.md) and [Weil's tube weighting](https://github.com/eliottcassidy2000/math/blob/ef4ada70bb6818dc2c8f42f860f086da0d01ebbd/research/weil-erdos367-pell-phase-bank-all-deficit-ratios.md). After taking the deficit ratio to one, the optimal residual for M positive arms is exponentially small. This is a nonuniformity of the marked limiting model, not a result for the unrestricted Erdős #367 product or a finite-label coupling.

Put ε=−log r and let J have weights proportional to exp(−εj)j^κ for j≥1, κ≥0. In the archive the phase is log_b(j)/ν, so write a=1/(ν log b)>0. Centering it by adding a log ε gives a log(εJ) modulo one. By normalized Riemann sums, εJ converges to a Gamma variable X of shape κ+1 and rate one. The centered phase law λ_* has Fourier coefficients
```
λ̂_*(k) = Γ(κ+1−2π i a k) / Γ(κ+1).
```
These convergence statements hold for each Fourier mode by applying the Riemann sums directly to x^(κ−2π i a k)e^(−x) away from zero and bounding the omitted tail by absolute value. Multiplication by the tube coefficients, which are summable and comparable in modulus to (1+k²)^−1, upgrades mode convergence to uniform convergence of the normalized centered profiles. Convolution by a positive probability bank is a sup-norm contraction, so the optimal M-arm residuals also converge for each fixed M. Rotating the original profile did not change the error norm.

## Sharp best-bank rate in the Gamma limit

Write A_k=|P̂_b(k) λ̂_*(k)| for positive k. By [Stirling on a vertical line](https://dlmf.nist.gov/5.11.E9),
```
A_k ≍ k^(κ−3/2) exp(−π² a k),     k→∞.
```
In particular none vanish. Equally spaced phases leave only the multiples of M, giving sup-norm residual at most 2Σ_(j≥1) A_(jM) ≪ A_M.

For the converse, let μ be any positive bank on at most M points. Its Toeplitz matrix (μ̂(i−j)) for 0≤i,j≤M has rank at most M by its decomposition into one rank-one matrix per arm. Its diagonal is one. Singularity forces the absolute row-sum norm of the difference from identity to be at least one. If E is the residual sup norm, then E ≥ A_k |μ̂(k)| in each nonzero mode. Hence
```
1 ≤ 2Σ_(k=1)^M |μ̂(k)| ≤ 2E Σ_(k=1)^M A_k^−1.
```
The final sum is O(A_M^−1) by exponential growth, proving the matching lower bound **including the power of M**. Thus the optimal Gamma-limit residual is Θ(M^(κ−3/2) exp(−π² a M)), unlike Θ_r(M^−2) at any fixed r<1. The proof uses bank rank, not a lower bound on atomic collisions, which would disappear in this continuous limit.

For κ>0 one quantitative sufficient crossover window follows directly. The derivative of x^(κ−2π i a k)e^(−x) has L¹ norm O(1+|k|), so normalized Riemann-sum error is O(min(1,ε(1+|k|))). Summing against the tube's Fourier envelope gives profile error O(ε log(2/ε)), uniformly over all positive banks. Whenever that error is o(M^(κ−3/2) exp(−π² a M)), the same sharp order holds jointly, for example at M≤(1−δ) log(1/ε)/(π² a) for any fixed δ>0 as M→∞. This is a sufficient joint window, not a claim about the full transition.

## Direct cusp quadrature improves the joint window

[Cauchy's explicit cusp kernel](https://github.com/eliottcassidy2000/math/blob/7a8730c24fb37e9ca5ddcd77960233be6b30cbfc/research/cauchy-erdos367-weighted-phase-bank-local-cusp-obstruction.md) gives a stronger uniform profile error directly in physical phase. For any output phase θ, use trapezoids of width ε on
`g_θ(x)=x^κ e^(−x)P_b(θ−a log x)`
from x=ε to infinity. The trapezoid sum differs from the desired Riemann sum only by (ε/2)g_θ(ε), and the omitted first interval contributes O(ε^(κ+1)). On the remaining intervals the error is at most a constant times ε² times the total variation of g_θ′ on [ε,∞). This follows by integrating against the quadratic interpolation remainder kernel on each cell, valid also for a jump of the derivative.

On smooth pieces the derivative variation is bounded by the integral of O(x^(κ−2)) below 1 and an integrable exponential envelope above 1. Its jumps have magnitude O(x^(κ−1)e^(−x)) at a geometric progression of x with ratio exp(1/a). Summing that progression uniformly in θ gives the same bound: O(ε^(κ−1)) for 0≤κ<1, O(log(2/ε)) for κ=1, and O(1) for κ>1. The normalizing Riemann sum admits at least these rates by the same argument with P_b replaced by 1. Thus the uniform error is
```
 O(ε^(κ+1)),          0≤κ<1;
 O(ε² log(2/ε)),      κ=1;
 O(ε²),              κ>1.
```
Consequently the sharp exponential estimate holds jointly for M≤(min(2,κ+1)−δ) log(1/ε)/(π²a), any fixed δ>0, as M→∞. For κ>1 this nearly doubles the earlier sufficient window. This is an upper bound for the discrepancy from the continuous profile, not a claim about the location of the actual onset of the quadratic regime.

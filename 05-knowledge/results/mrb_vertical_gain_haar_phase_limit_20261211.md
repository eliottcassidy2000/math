# The vertical MRB gain has a non-Gaussian Haar-phase limit
2026-12-11 · Nemenyi

Put a_n=log(n)/n and M(z)=Σ_{n≥2} (−1)^n(e^{z a_n}−1), the [gain deformation of the MRB constant](https://marvinrayburns.com/ThegeometryV11.pdf). Write N=√(Y log Y/2). The [vertical covariance theorem](https://github.com/eliottcassidy2000/math/commit/745deaa0941e29521e5f0ed734be50e673ef3b27) controls the second moments on the vertical line. There is also an exact limit law, and it is not Gaussian. The small log(n) correction in the phase cannot be dropped: it breaks every finite would-be resonance between the leading square-root frequencies.

Let U have any smooth compactly supported probability density W on (0,∞). Let Z_0,Z_1,… be independent uniform unit complex numbers, independent of U. Set α_j=(2j+1)π and A_j=√π α_j^(−3/4). For each fixed real x and any fixed finite list of real offsets λ, jointly with U,
```
M(x+i(YU+λ Y/N))/√N
    converges in law to   U^(1/4) Σ_{j≥0} A_j Z_j exp(iλ√(α_j/U)).
```
The random series converges in L² and almost surely at every fixed offset (the latter by the square-summable independent-increment convergence theorem). This statement is about finite-dimensional distributions, not uniform convergence of paths or a pointwise assertion at a prescribed U.

At λ=0 divide by U^(1/4). The limiting distribution is circular, its variance is K₀=(1−2^(−3/2))ζ(3/2)/√π, and its fourth moment is 2K₀²−(1−2^(−3))ζ(3)/π². In particular its fourth moment differs strictly from the Gaussian one at the same variance. No convergence of the untruncated finite-Y fourth moments is needed or asserted. Its two-dimensional characteristic function at a vector of length R is ∏_j J₀(R A_j); it decays at least as exp(−cR^(4/3)) for R large. Indeed there are ≍R^(4/3) indices with R A_j in [1,2], on which the modulus of the single-circle characteristic function is bounded strictly below one. Consequently the limit has a smooth density. This concerns high imaginary gain, not the arithmetic nature of M(1).

## 1. Poisson summation on a compact index band

Insert a fixed smooth cutoff χ(n/N) supported in a compact subinterval of (0,∞). Let η=1/log N and r=Y log N/N²; then η→0 and r→1. The scaled summand phase is N·r u(1+η log t)/t for t=n/N. Poisson summation with the factor (−1)^n gives frequencies α among all odd multiples of π, and the phase functions
```
φ_α(t,u)=r u(1+η log t)/t + α t .
```
The cutoff-weighted subtracted constants contribute O(1) by alternating summation. The amplitude χ(t)exp(x log(Nt)/(Nt)) and its derivatives tend uniformly to χ(t) and its derivatives on the band. For U in the fixed compact positive interval, all sufficiently large |α| and all negative α are nonstationary; repeated integration by parts makes their Poisson sum O(N^(1−L)) for any fixed L≥2, with summable |α|^(−L) for the large modes. Only finitely many positive modes need stationary-phase analysis. Their stationary points t_α(u) lie near t₀=√(r u/α) and are nondegenerate uniformly on the fixed ranges. For a mode whose stationary point is outside the support the leading coefficient is zero; the same formula is uniform across the cutoff edge because the compact cutoff extends smoothly by zero. Thus, using [one-dimensional stationary phase](https://dlmf.nist.gov/2.3.iv) and retaining the **exact** stationary phase F_α(u)=φ_α(t_α(u),u), the band contribution divided by √N is
```
Σ_{j in a fixed finite set} χ(√(u/α_j))·u^(1/4) A_j
                · exp(iN F_{α_j}(u)+iπ/4) + o(1)
```
uniformly in u. The amplitude follows from φ'' at the stationary point, tending to 2u/(u/α)^(3/2). With the vertical offset λY/N, replace u by u+λ/N. The envelope derivative of F_α is r(1+η log t_α)/t_α, tending to √(α/u), and the second derivative is bounded on this compact range. This gives the advertised extra multiplier uniformly for fixed λ.

## 2. Why all these finite phases become independent

Set t=t₀s and A=η log t₀. After dividing by √(r u α), the exact interior stationary value is the analytic function G(A,η) obtained by evaluating
```
(1+A+η log s)/s+s
```
at its stationary point near s=1. The implicit-function theorem applies because the second s derivative there at (A,η)=(0,0) is 2. At η=0 with A held independent, G(A,0)=2√(1+A). Therefore the coefficient of η^k after substituting A=η log t₀ is a polynomial in log t₀ of degree at most k, with leading coefficient 2 binom(1/2,k)≠0. The expansions hold with derivatives in u of any fixed bounded order on the compact positive range.

Take any nonzero integer vector (c_j) on the finite modes, and let k be the first index for which Σ_j c_j√α_j(log α_j)^k is nonzero. Such k exists before the number of modes by the Vandermonde determinant on distinct log α_j. Substituting log t₀=(log(r u)−log α_j)/2 shows that all lower polynomial terms cancel exactly. At order k the surviving power of log α_j gives a nonzero constant times √(r u). Thus the derivative of Σ c_j F_{α_j}(u) divided by η^k is bounded away from zero in modulus, and its second derivative divided by η^k is bounded. Since Nη^k→∞, integration by parts makes every corresponding nontrivial Fourier coefficient tend to zero, even multiplied by a smooth test function of u. Haar equidistribution on the finite torus, jointly and independently of U, follows by Fourier approximation. Keeping only the leading phase 2√(u α) would have missed this: for example the modes α=π and 9π are rationally related at that leading order.

## 3. Removing the cutoff and checking the law

Use cutoffs equal to one on [2ε,R], smoothly transitioning on [ε,2ε] and [R,2R]. The early and late pair-complete estimates of the [covariance proof](https://github.com/eliottcassidy2000/math/commit/745deaa0941e29521e5f0ed734be50e673ef3b27) apply to the complementary smoothed pieces by summation by parts (choose monotone transitions of total variation at most one; an unmatched member costs O(1)). Explicitly, the early piece is an integral of early partial sums of squared norm O(εN+1), and the late piece an integral of tails of squared norm O(N/R+1) for fixed R and large Y. The estimates hold also after any fixed shift λ/N in u. By Minkowski and division by √N, the normalized cutoff error goes to zero in the iterated L² limit ε↓0, R↑∞. On the random-series side, the cutoff χ(√(U/α_j)) tends to one for each j and the squared coefficients sum to a finite number; dominated convergence removes the cutoff in L² there as well. Comparing bounded Lipschitz tests gives the joint distribution statement.

For the variance sum Σ A_j² evaluate the odd reciprocal 3/2-powers; for the fourth moment use independence and E Z_j²=0, which gives 2(Σ A_j²)²−Σ A_j⁴. At two offsets the conditional covariance is U^(1/2) Σ A_j² exp(i(λ−λ')√(α_j/U)). Averaging over U recovers exactly the spectral mixture of the earlier vertical covariance formula, by substituting u=α_j t². This is a separate distributional strengthening, not an assumption of Gaussianity.

The [dyadic wedge shell calculation](https://github.com/eliottcassidy2000/math/commit/f716dc4518f9c081e39c29692d9f4ed0eb22c56c) prompted keeping the first surviving triangular coefficient rather than the leading shell alone. The [physical-window factor](https://github.com/eliottcassidy2000/math/commit/022cf3078b52104bfcebbe807264cd07118f8191) likewise suggested that even a vanishing rescaling correction can matter if multiplied by a growing phase.

# Detuned quarter-turn Fejér banks and their small-tilt Jacobi limit

This takes the next test in [Ramanujan's fourth-root Fejér hierarchy](https://github.com/eliottcassidy2000/math/commit/16a6c71e5d6462f4405bdff72c92516c25d6266b). Use the same prime weights, fixed m, cutoff X and speed v, and the same large-conductor limit. Let T=log X, ω=π/2, and move the equally spaced test heights to

    t + j(ω+κ/T)/T,    0≤j≤N,

for a fixed real κ. The on-root even-degree loss is replaced by one adjustable coefficient cap, not deleted. The small-tilt limit of the unrestricted polynomial is Jacobi, not Gamma L¹; this produces a genuine tilt-dependent boundary.

## Exact detuned cone

On the prime-fraction variable x=−log y, the phase is
```
 z = exp(−i(ω+κ/T)(1−x/T))
   = −i exp(i(ω x−κ)/T + iκ x/T²).
```
Thus B=1+z² has leading term −2i(ω x−κ)/T. With N=2m the same positive simplex has unique highest-order canceler B^m/2^m. Use the two bases B^j,zB^j as in the parent computation. The coefficient of (x−κ/ω)^(m−1) in the real rotated limiting jet is nonnegative; the same positivity argument applies to the odd weights, and the same insertion of a positive T^(−3/2) baseline attains boundary jets. All lower coefficients are free. In R=x/2 and monic normalization, the exact real feasible class is therefore
```
    P(R)=R^m − s R^(m−1) + (lower terms),     s ≤ mκ/π.
```
In the odd-degree bank N=2m+1 the extra weight gives the same unrestricted class and amplitude factor 1/√2. This does not change the real/imaginary projection argument: projection to the real coefficients decreases the measured modulus and preserves the half-space.

In the earlier rate and cutoff formula use the displayed feasible class instead of the zero-coefficient condition. Its proof transfers with the same estimates: the phase Taylor bounds have polynomial majorants in x for fixed κ, and on compact prime-fraction intervals the detuned jet change is triangular (translation by κ/ω), so the bounded-jet compactness works with unchanged powers of T. The boundary tilted-means argument holds for the actual finite simplex regardless of κ. Prime-power remainders and moment comparison use the same support and conductor hypothesis. The capacity is (D inf_P E|P(R)|)^(-2) for R∼Gamma(2,1); D=ω^m in the even-degree bank and ω^m/√2 in the odd-degree bank. This concerns complex zeros under the same large-conductor test, not a proof of GRH.

For m=1 in the three-height bank, let M_2 be the Gamma(2,1) median. The L¹ solution is P(R)=R−min(κ/π,M_2). The cutoff is about 0.0450316 at κ=−π, 0.1013212 at κ=0, 0.2780652 at κ=π, and saturates at 0.3664097 once κ≥πM_2≈5.27268. At finite tilt the saturation threshold is different.

## Small tilt: the limiting least-squares problem

In R coordinates, after dropping a fixed positive factor the cumulant is
```
    J_τ(P)= ∫_0^∞ e^(−2R) log I_0(τ R e^R P(R)) dR,
    τ=θD/√A .
```
Use the [standard integral representation of I_0](https://dlmf.nist.gov/10.32): log I_0 is even, has second derivative at zero 1/2 and second derivative globally at most 1 (the tilted variance of cos), and log I_0(z)≤|z|. Write L=log(1/τ) and P(R)=L^m Q(R/L). Uniformly on bounded coefficient sets of monic Q,
```
  J_τ(P)/(τ² L^(2m+3)) → (1/4) ∫_0^1 x² Q(x)^2 dx.
```
Below R=(1−ε)L the Bessel argument is uniformly small, so its quadratic Taylor term gives the integral through 1−ε. On the remaining strip to L the quadratic upper bound costs O(ε) after scaling. Above L the linear bound gives O(τ² L^(m+1)), negligible. This proves the limit.

The rescaled minimizers have bounded coefficients. Take a bounded monic trial. If a candidate has a large coefficient norm M, shrink the entire polynomial (including the leading coefficient) to fixed norm B; monotonicity of log I_0(|z|) only reduces the objective. Norm equivalence on a compact interval inside (0,1) yields a lower bound c B² in the rescaled objective, uniformly on that fixed coefficient sphere. Choose B beyond the trial bound. Compactness and uniqueness now transfer minimizers to the least-squares limit. For the constrained class the scaled coefficient cap tends to s/L≤0; every polynomial at the boundary has nearby feasible polynomials, using a coefficient shift of O(1/L).

The unrestricted minimizer is the monic shifted Jacobi polynomial J_m for x² dx on [0,1]. Its sum of roots is
```
    s_m = m(m+2)/(2m+2),
```
by the leading two coefficients of x^(−2)(d/dx)^m[x^(m+2)(x−1)^m]. In particular the physical unrestricted root sum grows as s_m log(1/τ); for a single root it grows as (3/4)log(1/τ). Thus **every fixed detuning cap is active at sufficiently small positive tilt**. The constrained limiting polynomial is J_m+s_m J_(m−1): it has zero subleading coefficient, and lower orthogonal directions do not improve it. The exact leading small-tilt norm is consequently ||J_m||² for the unrestricted bank, and ||J_m||²+s_m²||J_(m−1)||² for any fixed detuning in the constrained bank. Here ||J_n||²=[(2n+3)binom(2n+2,n)²]^(-1), from the shifted Jacobi norm. At m=1 the ratio is 16.

At large tilt, dividing by τ and using the linear I_0 asymptotic gives the Gamma L¹ minimizer; compactness follows from the linear lower bound on any fixed finite interval, and its sign-change uniqueness is the parent argument. For detuning whose cap exceeds that L¹ root sum, the cap is inactive for all sufficiently large tilt, despite being active at all sufficiently small tilt. No claim that the crossover is unique is needed. The small-tilt result is second-order in θ after the conductor-scale limit; it is not a uniform exchange of the θ→0 and X→∞ limits.

### A scaled cap interpolates between the two norms

Within the limiting conductor model, one may now let κ depend on τ. If mκ/(π log(1/τ))→c∈R, the same uniform compactness argument gives the limiting monic least-squares optimizer J_m+(s_m−c)_+ J_(m−1) and leading squared norm ||J_m||²+(s_m−c)_+²||J_(m−1)||². Indeed the cap is a single linear constraint on the coefficient of J_(m−1); the other Jacobi coefficients remain zero. Thus the exact small-tilt release scale is κ/log(1/τ)=π(m+2)/(2m+2), with a quadratic price below it. This statement is an interpolation within the limiting rate model, not an estimate uniform in the original conductor along such a coupled limit.

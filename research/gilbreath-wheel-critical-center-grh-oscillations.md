# Under GRH, the smooth critical wheel center flips both ways

Combine the [integrated inert-prime error](https://github.com/eliottcassidy2000/math/blob/d434f55f30b02e994b9f59c6612f16a5bbcc4056/research/gilbreath-wheel-critical-center-integrated-prime-race.md) with the [discrete cube-root upgrade](https://github.com/eliottcassidy2000/math/blob/a1f467d8354b99634f71b5579650e3335181bfdb/research/gilbreath-wheel-primorial-reference-cube-root-upgrade-cost.md). Assume RH for ζ and for the single real primitive character χ modulo 3. Let z be the last prime in the inert prefix at budget log X, set Y=log log X, and write m_max(X) for the maximum number of endpoints requiring four flips on one odd wheel. Then
```
sqrt(z) log(z) · log[(1−m_max(X)/X²)/(C/sqrt(Y))]
  = F(log z) + O(1/log z),
F(u) = Σ_(γ>0) [m_χ(γ)−m_ζ(γ)] cos(γu)/(1/4+γ²).
```
The series converges absolutely. It has zero mean and positive mean square. The smooth critical target floor[X²(1−C/sqrt(Y))] is feasible for arbitrarily large X and infeasible for arbitrarily large X. Both signs have positive lower density in the clock u=log log X; this part needs **no linear independence of zero ordinates**.

## Why there is no square-prime bias

Use ψ(t) and ψ(t,χ) with von Mangoldt weights. Their difference places weight two on odd powers of primes 2 mod 3, and zero on even powers away from 3. The prime 3 and removing 2 from the budget contribute only O(log t), and the discrepancy from powers of exponent at least three is O(t^(1/3) log² t). Thus
```
E(t) = ψ(t)−ψ(t,χ)−t + O(t^(1/3) log² t),
A(t) := ∫_1^t E(v)dv
      = Σ_ρ c_ρ t^(ρ+1)/[ρ(ρ+1)] + O(t^(4/3) log² t),
```
where each zeta zero has coefficient −1 and each χ zero +1, with multiplicity.

For the second line, the once-integrated explicit formula follows by using Perron's kernel t^(s+1)/(s(s+1)) against −L'/L(s), taking the difference of the two functions, and shifting to Re s=−1/2. The pole at 1 gives t²/2 and cancels the integral of t; the crossed kernel pole at 0 and the shifted contour contribute O(t log t). The zero sums are absolutely convergent on the line under the hypothesis. Compare [Dudek–Grenié–Molteni for the identical zeta smoothing](https://sites.unimi.it/molteni/research/papers-pdf/36-molteni-Primes_in_explicit_short_intervals_on_RH.pdf) and the [Dirichlet explicit formula via the logarithmic derivative](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-48/issue-2/Explicit-formulas-for-Dirichlet-and-Hecke-L-functions/10.1215/ijm/1258138394.pdf). In particular there is no signed order-t^(3/2) term from prime squares after integration: this is the nonsquare residue class itself, not the usual difference between the two residue classes.

## The second integration and its signed coefficient

For g(t)=log(1+1/t)/(2 log t), integrate the remaining term by parts:
```
−∫_z^∞ E(t)g'(t)dt = A(z)g'(z) + ∫_z^∞ A(t)g''(t)dt.
```
Here g'(t)=−1/(2t²log t)+O(1/(t²log²t)) and g''(t)=1/(t³log t)+O(1/(t³log²t)). With Re ρ=1/2, the zero sum for A(t) is bounded absolutely by a constant times t^(3/2). Replacing these two derivatives by their displayed leading terms thus costs O(z^−1/2/log² z). For each zero,
```
∫_z^∞ t^(ρ−2)/log t dt
  = z^(ρ−1)/[(1−ρ) log z] + O(z^−1/2/(|1−ρ|log² z)).
```
This follows by one integration by parts, with the derivative of 1/log t bounded absolutely. Multiplying by the integrated coefficients and combining with the boundary contribution gives c_ρ/[2ρ(1−ρ)]. The nonzero conjugate pairs double the cosine coefficient, since ρ(1−ρ)=1/4+γ². The O(t^(4/3) log² t) part, the wheel's positive upgrade, and the earlier integrated-race remainder under GRH are all smaller than z^−1/2/log² z.

## Nonzero variance, signs, and the actual finite threshold

There is no ordinate zero: η(s)/(1−2^(1−s)) is negative on 0<s<1 for ζ, and L(s,χ)=Σ_{n≥0}[(3n+1)^−s−(3n+2)^−s] is strictly positive for real s>0. Thus the series has mean zero by absolute convergence. Combine common frequencies first; the positive-frequency zero counts differ by (T/(2π))log 3+O(log T), by the [Dirichlet zero-count formula of Bennett–Martin–O'Bryant–Rechnitzer](https://arxiv.org/abs/2005.02989) and the usual zeta Riemann–von Mangoldt formula. Hence at least one combined coefficient is nonzero. Orthogonality of distinct real frequencies gives mean square (1/2) times the sum of their squared coefficients, strictly positive.

A bounded real function with zero Cesàro mean and positive Cesàro mean square must spend positive lower fractions of long intervals [0,T] above some δ>0 and below −δ. Indeed the mean absolute value is bounded below by the mean square divided by the sup norm, and each of the positive and negative parts has asymptotically half the mean absolute value. The uniform error tends to zero. Also log z=log log X+o(1) by the budget and the progression PNT, and F is uniformly continuous by the absolute Fourier sum. This transfers both signs and the stated density lower bounds to the cutoff clock. Finally a fixed nonzero oscillation in the normalized statistic yields a difference in population of order X²/[sqrt(Y) sqrt(z) log z], which tends to infinity and is thus visible past integer rounding. A negative sign makes the target feasible and a positive sign rules it out.

Three archive routes: the [Ramanujan atom pair-correlation](https://github.com/eliottcassidy2000/math/commit/6a7d7931bd2e3899d0735f50623a264d207aeb7b) suggests using an exact mean square to certify a surviving frequency; the [mirror trace census](https://github.com/eliottcassidy2000/math/commit/3c32a81ffff64e05e3abd9dc6404a35871f91f51) motivates merging true duplicates before reading a signed trace; the [supersingular cubic-shape archive](https://github.com/eliottcassidy2000/math/commit/33f9f99615a8cd9fa5f6a0f4309f2335834a0fd6) distinguishes Frobenius powers by residue rather than by support alone. Here that last distinction removes the prime-square bias. This is a conditional result about a wheel statistic, not a proof of RH or about actual consecutive-prime gaps.

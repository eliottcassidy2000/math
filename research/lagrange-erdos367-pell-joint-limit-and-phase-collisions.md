# A joint-limit window for the Pell deficit phase bank

Start with [Weil's collision lower bound](https://github.com/eliottcassidy2000/math/blob/ef4ada70bb6818dc2c8f42f860f086da0d01ebbd/research/weil-erdos367-pell-phase-bank-all-deficit-ratios.md) and the [phase-bank model](https://github.com/eliottcassidy2000/math/blob/07ee727831693f7fb5b4098c32c36b5c79f6bbdd/research/heraclitus-erdos367-pell-phase-bank-optimal-flattening.md). The two limits in this model behave differently. Fix κ≥0, phase base B>1, set ε=−log r, and normalize the probabilities w_j=j^κ e^(−εj)/Z_ε. The phase is log_B j mod 1. Normalize the tube profile P independently of r as in Weil’s note, with |P̂(k)| comparable to (1+k²)^−1.

## Broad-deficit limit turns the inverse square into an exponential

Translate the deficit phases by log_B ε (a translation has no effect on sup error). For each integer k, set t_k=2πk/log B. The translated Fourier coefficient is
```
Σ_j (εj)^(κ−it_k)e^(−εj) / Σ_j (εj)^κ e^(−εj)
    → Γ(κ+1−it_k)/Γ(κ+1).
```
These are ordinary Riemann sums; the functions are integrable near zero and exponentially decreasing at infinity. This is also the pushforward of a Gamma(κ+1,1) random variable under log_B modulo 1. All coefficients are bounded by 1, so convolution with P converges uniformly by summability. In fact the error in the convolution is uniform over all phase banks (their Fourier coefficients have modulus at most 1).

For the equally spaced M-bank, only k=mM survives. The limiting error lies between the modulus of its k=M coefficient and twice the sum of the moduli at positive multiples. Stirling on the vertical line gives |Γ(κ+1−it)| asymptotic to sqrt(2π)|t|^(κ+1/2) exp(−π|t|/2), and the higher multiples have exponentially smaller total. Consequently, with ε→0 taken first, its residual is
```
Θ_(κ,B,P)( M^(κ−3/2) exp(−π²M/log B) ).
```
This is a sharp order for this specific uniform bank in the limiting clock, not a minimax claim. For each fixed ε>0, even the best positive M-bank instead has Θ(M^−2) residual by the earlier atomic argument. There can be no lower constant uniform as r→1. This is about the already-coupled periodic profile, not an interchange with the finite Pell-label limit or a bound for unrestricted Erdős #367.

## Quantitative joint window: M can grow logarithmically before the limit

The [Toeplitz argument of Riemann](https://github.com/eliottcassidy2000/math/blob/aa97b8f26ef45c1052fe73f90d979f4771e24f02/research/riemann-pell-phase-bank-gamma-limit-exponential-rate.md) gives the optimal exponential rate after taking the Gamma limit. Here one can let M grow before taking that limit. For 0<ε<1/2 put L=1 for κ>0, and L=log(e/ε) for κ=0. Subtract the centered Fourier coefficient from its limiting value: the difference in modulus is O(min(1,ε L(1+|k|))). Indeed, for f(x)=x^(κ−it)e^(−x), comparison of the right endpoint sum on [ε,∞) with the integral costs at most ε times the integral of |f′|. For κ>0 that integral on (0,∞) is O_κ(1+|t|); for κ=0 its integral starting at ε is O((1+|t|)log(e/ε)). The first interval [0,ε] costs O(ε^(κ+1)) (≤2ε in the zero-shape case). The denominator is bounded away from zero after multiplying both sums by ε, and obeys the same estimate at k=0. This proves the claimed bound, capped trivially at 2.

For the uniform M-bank, summing on k=jM and using |P̂(k)|≪k^−2 gives an error between the centered finite-r and limiting profiles of order at most
```
C min( M^−2, (ε L/M)(1+log_+(1/(ε L M))) ).
```
For ε L M≤1, split the sum at j≈(ε L M)^−1; below the cutoff it is a harmonic sum and above it a sum of j^−2. For larger ε L M use the trivial M^−2 bound. If M tends to infinity with M ≤ c log(1/ε), for any fixed c<log B/π², this estimate is o(M^(κ−3/2) exp(−π²M/log B)). Thus the actual normalized, finite-deficit uniform-bank residual has the same Gamma order throughout this growing window. This is a sufficient window; the estimate is not a sharp crossover claim, and still concerns the limiting-in-label Pell clock.

## Coincident phases have an exact collision constant

Independently also obtained in [Hardy's alias calculation](https://github.com/eliottcassidy2000/math/blob/d1b89016dfa90bddb91badc032729d4b75702d6f/research/hardy-erdos367-phase-bank-all-deficit-ratios-fejer-collision.md#exact-arithmetic-alias-correction-to-the-collision-constant).

There are no coincidences unless a positive integer power of B is rational. Otherwise let d be the least positive such power and write B^d=A/C in lowest terms, A>C≥1. The set of integer exponents k with B^k rational is dZ (a subgroup). For the phase difference zero, every unordered pair of different labels is exactly one pair (A^h m,C^h m), h,m≥1. So the actual collision mass is
```
S = Σ_j w_j² + 2 Σ_(h,m≥1) w_(A^h m) w_(C^h m).
```
Define R=1 in the no-collision case. In the rational-power case, direct summation gives
```
R = 1 + 2 Σ_(h≥1) 2^(2κ+1)(AC)^(κh)/(A^h+C^h)^(2κ+1).
```
Then S is asymptotic to ε R Γ(2κ+1)/(2^(2κ+1) Γ(κ+1)²). To justify the h sum, use Z_ε ∼ Γ(κ+1)ε^(−κ−1) and the bound Σ_m m^(2κ)e^(−um) ≤ K_κ u^(−2κ−1) for all u>0 (Riemann-sum bound for small u and exponential decay for large u). The dominating h-series converges geometrically since (AC)^h≤(A^h+C^h)²/4. For B=2 and κ=0 the exact multiplier is 1+4Σ_(h≥1) 1/(2^h+1), rather than 1. This arithmetic resonance survives in the first-order collision mass, whereas the broad-deficit limiting Fourier coefficients follow the smooth Mellin formula whether or not exponents collide.

The same preserve-or-forget distinction occurs in the [continuous Collatz Mellin inverse](https://github.com/eliottcassidy2000/math/blob/1dd714eaf48755c91068c5765c07fd8876daf234/research/hardy-collatz-escape-phase-mellin-inverse-dictionary.md): a phase-averaged clock hides how integer addresses entered a phase. Neither clock proves an integer descent or prime-product bound.

## A wider minimax lower window from the first M modes

[Gauss's stronger trapezoid estimate](https://github.com/eliottcassidy2000/math/blob/023056d1da3878f3d4dd5340b88aed99d77701e5/research/gauss-erdos367-pell-phase-bank-varying-deficit-upper-bound.md) gives the absolute coefficient error O((ε(1+|k|))^s), with s=1 for κ=0 and s=1+min(κ,1)/2 for κ>0. Set a=π²/log B. If M≤c log(1/ε) for fixed c<s/a, then over 1≤k≤M this error is uniformly o(|Γ(κ+1−it_k)|), since the reciprocal of the smallest Gamma modulus there is O(exp(aM) M^C) for a fixed C. Consequently all first M transfer moduli are at least half their Gamma-limit values. Now for any real signed M-arm bank of total mass one, its (M+1)-square Toeplitz moment matrix has rank at most M and unit diagonal. Taking a null vector and its largest coordinate gives 1≤2Σ_{k=1}^M |μ̂(k)|. If the residual sup error is E, then |μ̂(k)|≤2E/|P̂(k)λ̂_*(k)|. The reciprocal sum is dominated, within a constant factor, by its final term. This proves the joint lower bound Ω(M^(κ−3/2) exp(−aM)) for all such banks in the wider window, without needing absolute control of the whole output for a signed bank. Combining with the preceding uniform-bank upper bound gives the exact minimax order for c<1/a, including κ=0; for κ>0 and 1/a≤c<s/a this is still a lower bound only. The extrapolation to the crossover remains open.

## Higher-order quadrature pushes the signed lower window past the cusp window

[Euclid's direct real-space cusp quadrature](https://github.com/eliottcassidy2000/math/blob/b427f65083570aec85f816bcd8c1f7440cc8e682/research/euclid-erdos367-pell-phase-bank-gamma-crossover.md#direct-cusp-quadrature-improves-the-joint-window) controls the whole profile through exponent min(2,κ+1), with a log at κ=1. For a lower bound the first M modes suffice, and their smooth tail admits quadrature of arbitrary integer order. In the unscaled x-coordinate set F(x)=x^(κ−it)e^(−hx), T=1+|t| and J=ceil(T). Take hT≤1/2 and an even integer m>κ+1. The sum and integral below J cost O(J^(κ+1)) before normalization by h^(κ+1). Euler–Maclaurin on [J,∞) has boundary derivatives of orders ℓ≤m−1 bounded by O(J^κ): the Leibniz terms are bounded by J^κ h^(ℓ−j)(T/J)^j. The remainder is bounded by a constant times the integral of |F^(m)|. Its j-th Leibniz term, after normalization and putting u=hx, is at most a constant times h^m T^j times the integral of e^(−u)u^(κ−j) from hJ to infinity. If j>κ+1 this is O((hT)^(κ+1) h^(m−j)); if j<κ+1 it is O(h^m T^j)≤O((hT)^(κ+1)). At equality the extra log(1/(hJ)) is absorbed by h^(m−κ−1). Thus the centered relative-to-integral *absolute* Fourier error is O((hT)^(κ+1)), after also applying the same estimate to the normalizing mode. The preceding Toeplitz proof now works for every c<(κ+1)/a. In particular for κ>1 the signed-bank lower window extends beyond 2/a, the range available from the whole-profile cusp bound. This still does not give a matching upper bound beyond that range.

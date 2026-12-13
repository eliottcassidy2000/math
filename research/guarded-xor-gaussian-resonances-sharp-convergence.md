# Gaussian resonances give the exact first correction for guarded XOR

Start from the [Gaussian fixed-imbalance ratio](https://github.com/eliottcassidy2000/math/commit/9319db829492a728e28326cc1bb4b709a951e7fe) and the [Hamming-shell fairness envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/dabd6c750dbd1b5dac16a06f81d6dba3bfcd238a/abstract-concepts/exchangeable-apex-rejection-hamming-shells.md). For matched-bank size m, side imbalance d≥1 fixed, and fixed p∈(0,1), let q=1−p, z=q+ip, and B_m=(p²+q²)^m. Let A_m be the optimal fair-rejection probability in the offline model.

**Result.** If neither the real nor imaginary part of z^d vanishes, then
`A_m/B_m=|Re z^d|+|Im z^d|+O(exp(−c m))`
for some c>0 depending on p,d. If one part vanishes, then
`A_m/B_m=|Re z^d|+|Im z^d|+ d |z|^d / sqrt(2πm) + O(1/m).`
In particular at fair bias the approach is exponential for odd d, but even positive d has the explicit positive square-root correction. The reported O(m^−1/2) bound is sharp exactly at resonant Gaussian angles, not generically. Stable, nonzero channels separately converge exponentially even at a resonance of the other channel.

## Proof

Normalize the signed shell polynomial by B_m. As in the source, in each parity channel the sign-adjusted coefficients are convolution of b_m, the binomial mass with parameter ρ=p²/(p²+q²), and finitely many signed a_j. Their generating polynomials are
`L_0(t)=Re(q+ip√t)^d` and `L_1(t)=Im(q+ip√t)^d/√t`.
(The real and imaginary parts here are formulas for real t near 1.) Define μ=L_r(1)=Σa_j and ν=L'_r(1)=Σj a_j. The rejection ratio is the sum of the two convolution L1 norms.

On |k−mρ|≤ηm with η small and fixed, b_m(k−j)/b_m(k) is uniformly close to 1 for fixed j, by the exact falling-factorial ratio and interior ρ. If μ≠0 the convolution therefore has the same sign as μ there. Outside this band its L1 mass is bounded by a finite linear combination of exponentially small binomial tails. Since its signed total is μ, the excess over |μ| is exponentially small.

If μ=0, on |k−mρ|≤m^(2/3) the ratio expands as
`b_m(k−j)/b_m(k)=1+j(k−mρ)/(mρ(1−ρ))+O(1/m+(k−mρ)^2/m²)`.
Indeed the ratio is the product of j terms (k−i)/(m−k+i+1) times ((1−ρ)/ρ)^j. The error after averaging against b_m is O(1/m); outside the band the error is bounded by binomial tails. Thus the L1 norm is
`|ν| E|K−mρ| / (mρ(1−ρ)) + O(1/m)`.
For K∼Bin(m,ρ), the exact identity E|K−mρ|=2mρ(1−ρ) Pr(Bin(m−1,ρ)=floor(mρ)) follows by subtracting the mean on the upper tail and peeling off one trial. Stirling gives sqrt(2mρ(1−ρ)/π)(1+O(1/m)). At a vanishing coordinate, differentiating its angle (the derivative of arg(q+ip√t) at 1 is pq/(2(p²+q²))) gives |ν|=d|z|^d pq/(2(p²+q²)). Since sqrt(ρ(1−ρ))=pq/(p²+q²), the coefficient is d|z|^d/sqrt(2π) as claimed.

This estimates an offline rejection rate. It has no bearing on the fixed-deadline AMM task or the probability law of prime-derived Gilbreath marks.

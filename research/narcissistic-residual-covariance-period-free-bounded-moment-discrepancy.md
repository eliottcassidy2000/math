# Period-free bounded discrepancy for moments of the quadratic residual sieve covariance

The [moving-window sign theorem](https://github.com/eliottcassidy2000/math/blob/f6dce3459f14541783336ace95b5fb5aa3d7e164/research/narcissistic-quadratic-residual-quantitative-tie-band.md) uses a finite CRT period and an anti-concentration estimate because the sign function is discontinuous. For the **covariance prediction itself**, and for any fixed polynomial in finitely many of its translates, there is a stronger exact error: the sum on any interval differs from its CRT expectation times the length by **O(1)**, uniformly in the interval and in the translations. This is a statement about moments of the *prediction*, not the unaveraged prime-pair correction or its sign.

Let R(t) be the [residual quadratic product](https://github.com/eliottcassidy2000/math/blob/53c533d02614b5d957c0cafe8cd3ad522bfc4990/research/heraclitus-narcissistic-quadratic-residual-covariance-signs.md) with the prime 5 removed. Its local factors are C_p(t)=1+(pW_p(t)−16)/(p−2)^4 at the split primes p≥13. Each is everywhere positive and differs from 1 uniformly by O(p^(−3)). Fix a finite list of translates u_j and nonnegative integer powers k_j with total degree K. For
```
G(t) = ∏_j R(t+u_j)^(k_j),     f_p(t) = ∏_j C_p(t+u_j)^(k_j),
μ_p = (1/p) Σ_(a mod p) f_p(a),     b_p(t) = f_p(t)−μ_p,
```
we have |μ_p−1| ≪_K p^(−3) and ∑_(a mod p)|b_p(a)| ≪_K p^(−2), with constants independent of all u_j.

Expand the product as a sum over finite squarefree prime sets S: the S term is ∏_(p∉S) μ_p times ∏_(p∈S)b_p(t). The expansion is absolutely and uniformly convergent. For S nonempty, the periodic term has mean zero by CRT. For any integer interval I, remove complete periods; the absolute remaining sum is bounded by the full-period absolute sum, which **factors** by CRT as ∏_(p∈S)∑_a|b_p(a)|. Therefore
```
|Σ_(t∈I) G(t) − |I| ∏_p μ_p|
≤ ∏_p (|μ_p| + Σ_a|b_p(a)|) < ∞ .
```
This bound depends only on K. On an arithmetic progression t=a+qj in the lag variable, exactly the same proof works for p not dividing q, since the step is invertible there; pull the p|q factors out as constants. Their product is bounded uniformly in q by the O_K(p^(−3)) local estimate. The discrepancy remains O_K(1), even if the modulus, phase and translations move with the interval. The expectation must of course use the frozen local factors. The proof compares against the full-product mean without ever taking the interval longer than an entire CRT period.

## A numerical calibration with no sign cliff

At each split p the W-values 6,4,1 occur at 1,2,2 residues; the rest give zero. Thus E W_p=16/p and E W_p²=70/p. In particular E R=1 and
```
Var(R) = ∏_(p≥13, p≡1 mod 4) [1+(70p−256)/(p−2)^8] − 1.
```
These two moments have additive O(1) interval errors; on a conditional wheel use the frozen local factors as above.

This distinction matters: the third-order average over unaveraged sieve corrections has local residue-dependent fluctuations of larger size and is not covered here. Likewise the bound on continuous polynomial moments does not imply bounded discrepancy for the sign indicator or estimate the corresponding actual prime counts. The shared mechanism with the archived [period-free bounded-discrepancy approach](https://github.com/eliottcassidy2000/math/commit/2580dcdb1114f64b96c0901f26ab462f348dee8d) is to charge the remaining part of each complete period by its own absolute mass rather than by its length; here CRT factorization makes the charges summable.
# Exact high-accuracy constant for independent one-hit scale banks

Cycle 53/223. [Source 209](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000209-or-probabilistic-degree-real) discusses factors 1 minus the sum of randomly selected inputs. We isolate the elementary independent sampling-rate covering problem, not general probabilistic degree or circuit complexity.

## Theorem
For each unknown integer m∈{1,...,n}, a trial at rate p succeeds iff exactly one of m independent Bernoulli(p) trials is one. Choose a deterministic bank of r rates p_i∈[0,1], with independent trials across the bank. Require probability of at least one success ≥1−e^(−L), simultaneously for every m. Let r(n,L) be the least bank size. Then, as n→∞ and L→∞ jointly,

    r(n,L)/(L log n) → 1/B,
    B = ∫_0^∞ −log(1−t exp(−t)) dt/t
      = Σ_(j≥1) (j−1)!/j^(j+1)
      ≈ 1.15769475268.

The asymptotic constant 1/B≈0.8638 is attained by dense equal spacing on the logarithmic rate axis (with bounded-size endpoint patches). This is a sharp all-scale tariff within this particular sampling model.

## Lower bound
Write u_m(p)=mp(1−p)^(m−1), H_m(p)=−log(1−u_m(p)) for m≥2, interpreted by continuity at p=0,1. Independent trials multiply the failure probabilities, so Σ_i H_m(p_i)≥L.

For H(t)=−log(1−t e^(−t)), note H(t)/t extends continuously at zero with value 1 and decays exponentially at infinity. We claim
`limsup_(M→∞) sup_p Σ_(m≥M) H_m(p)/m ≤ B`.
For p≥M^(−1/2), mp≥√M and u_m≤e·mp e^(−mp); for sufficiently large M this is ≤1/2, so H_m≤2u_m and its weighted sum is at most 2e·p exp(−Mp)/(1−exp(−p)), tending uniformly to zero. For 0<p<M^(−1/2), u_m≤e^p mp e^(−mp). The upper bound is uniformly separated from 1 for large M. By the mean value theorem for −log(1−u),
`H_m(p) ≤ H(mp)+O(p·mp·e^(−mp))`
with absolute constant. Its weighted error summed over m≥1 is O(p); the main full sum is p Σ_(m≥1) H(mp)/(mp), a Riemann sum tending to B as p→0. The continuous integrand has an exponential tail, hence this convergence is uniform for 0<p<M^(−1/2) as M→∞. p=0 is trivial. This proves the claim.

For any tolerance ε>0 choose M so all rates have total tail weighted hazard ≤B+ε. Sum the constraints m=M,...,n with weights 1/m to obtain r(B+ε)≥L Σ_(m=M)^n 1/m. This yields the desired limiting lower bound.

## Upper bound
Fix arbitrary ε>0 small. Choose 0<a<b<∞ with ∫_a^b H(t)dt/t≥B−ε. Choose M large enough that b/M is small, and for m≥M and mp∈[a,b], H_m(p) uniformly approximates H(mp) to within ε/(1+log(b/a)); this follows from (1−t/m)^(m−1)→e^(−t) uniformly on the compact [a,b]. Use a geometric bank of p values between a/n and b/M, extending by one log step on each end, with logarithmic spacing Δ=(B−4ε)/L. For any m∈[M,n], the logarithmic t-values=log m+log p inside [log a,log b] form a translated mesh of spacing Δ. The Riemann sum Δ Σ H(mp) over that mesh converges uniformly in translation to ∫_a^b H(t)dt/t as L→∞. With the uniform finite-m loss just bounded, Δ Σ H_m(p)≥B−3ε for all sufficiently large L, hence total hazard≥L. The bank size is log(n b/(M a))/Δ+O(1). For the finite set m<M use p=1/m repeated O(L) times per m (p=1 solves m=1 exactly). These extra O_M(L) trials are negligible relative to L log n as n→∞. Thus limsup r/(L log n) ≤1/(B−4ε). Let ε→0; the lower bound matches. Expansion −log(1−u)=Σ u^j/j and Tonelli give the series by integrating t^(j−1)e^(−jt). This proves the stated constant.

## Three historical roots
- [Rule30 wrapped-one harmonic mass](https://github.com/eliottcassidy2000/math/commit/eaf97c5652aedf5d6f83c5cc0350561249bd1147): a conditional prior argument distinguishes ordinary row counts from harmonic-scale mass. Here harmonic weighting is exact and unconditional.
- [Collatz semiconvergent rate expense](https://github.com/eliottcassidy2000/math/commit/6a0b993ccd3f21a41ea40c420b13fefb0a81540): optimize against the true range of rates and not a single uniform cutoff. Our dense log grid has explicit cost rather than a named integer descent.
- [Clamped grid-port and valid-phase mass law](https://github.com/eliottcassidy2000/math/commit/f9b8e9bdac2739b5fbafea9287fa45eb1ef7bd2c): a single-scale coverage bump has a finite integrated mass; simultaneous coverage requires paying that mass across the entire log-axis.
The source proves general real probabilistic polynomial degree; this note only prices independent one-hit trials with deterministic rates. No probabilistic-degree lower bound beyond this model, prime-gap randomness or circuit theorem is claimed.

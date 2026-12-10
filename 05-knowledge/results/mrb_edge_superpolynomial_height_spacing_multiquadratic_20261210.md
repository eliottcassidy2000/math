# The MRB limiting edge has a deterministic super-polynomial spacing law

**Result.** For any fixed nonzero mean-zero periodic twist, the [MRB limiting random-phase field](https://github.com/eliottcassidy2000/math/commit/f08488a5e71ce340201b1e9135822e3171efd142) has the following **pathwise** property, uniformly in all phases and in its time parameter X∈(0,1]. Put L=log(1/δ) and let v_* be the unconditional rightmost edge. Every zero with Re w>v_*−δ is simple for δ small. Any two distinct such zeros have imaginary separation Δ satisfying
```
log Δ ≥ L exp((2 log 2−o(1)) log L / log log L).
```
In particular the separation exceeds every fixed power of 1/δ. The bound holds even though, when a realization enters the strip at all, zeros need not be confined to a bounded height range.

Consequently in any interval I whose length grows at most polynomially in 1/δ, there is at most one strip zero, and
```
Pr{a strip zero over I} = |I| Z(δ)
```
for all sufficiently small δ. Here Z is the expected strip zero count per unit height; the equality holds for the time mixture as well. Thus the per-unit asymptotics give actual hitting probabilities on every polynomial height window, while [the all-height squarefree law](https://github.com/eliottcassidy2000/math/commit/d96c6e53aeb3824b1876527db4e6c03620aab2da) addresses a genuinely different scale. No statement transfers these bounds to the original deterministic deformation.

## A zero determines many simultaneous phase clocks

Work first in the normalized variable z=w/√X. Divide out the nonvanishing first saddle. Write the resulting field as
```
F(z)=1+Σ_(j≥1) a_j V_j exp(−d_j z),
d_j=√c_j−√c_0>0,  a_j>0,  |V_j|=1.
```
At normalized real part s set r_j(s)=a_j exp(−d_j s) and B(s)=Σ r_j(s). The edge satisfies B(v_*)=1, and there are no zeros to its right. A zero s+it in the last δ of normalized real width satisfies exactly
```
Σ r_j(s)|V_j exp(−id_j t)+1|² = 2(B(s)−1) = O(δ).
```
This comes from the real part of the zero equation. In particular if two zeros in this strip have height separation T, their rotated phases give
```
||d_j T/(2π)||_(R/Z) ≤ C √(δ/r_j(v_*))
```
for every selected j, with one C independent of the selected frequencies.

Also at each such zero, F' differs from D_*:=Σ d_j r_j(v_*)>0 by O(√δ). Indeed the phase error is controlled by Cauchy–Schwarz with Σ d_j² r_j(s), and the change of real part costs O(δ). The second derivative is uniformly bounded for Re z≥v_*/2. Hence all these zeros are simple and no two can be within a fixed positive complex distance: their difference in the linear Taylor term cannot be canceled by the quadratic remainder.

## A multiquadratic norm enforces the spacing

Let q be a period of the twist. Write c_0=(2π/q)a with 1≤a<q. The frequencies c_0 n are active whenever n≡1 mod q; they belong to the same Fourier residue, so their normalized radius is exactly
```
r_n(v_*)=n^(-3/4) exp(−v_*√c_0 (√n−1)).
```
Choose the fixed square multiplier (q+1)^2 as anchor; its relative frequency is q√c_0. If N is the nearest integer to q√c_0 T/(2π), the anchor implies an error O(√δ). If N=0 then T=O(√δ), ruled out for distinct zeros by the local separation already proved.

Take k distinct primes p_i≡1 mod q, let P=∏p_i and D=2^k, and for each subset S let d_S=∏_(i∈S)p_i. All d_S are valid multipliers. The phase bounds and the anchor now give integers m_S, with m_empty=N, satisfying
```
|m_S−N√d_S| ≤ τ,   τ=C_q √δ P^(3/8) exp((v_*√c_0/2)√P).
```
For example multiply the approximate integer for (√d_S−1)√c_0 T/(2π) by q and add N; replacing the anchored phase by N costs at most a constant times √d_S √δ. That factor is absorbed in the displayed τ by the exponential (or by harmless enlargement changing its logarithm by O(log P)).

In K=Q(√p_1,…,√p_k) consider β=Σ_S m_S/√d_S. Its identity conjugate is DN+O(Dτ). In every other conjugate the N terms cancel by the sign-character sum, leaving absolute value ≤Dτ. Meanwhile Pβ is an algebraic integer, and β is nonzero because its identity conjugate is nonzero. The norm therefore gives
```
P^(−D) ≤ |N_(K/Q) β| ≤ 2DN(Dτ)^(D−1)
```
for sufficiently small τ. This is an elementary simultaneous approximation bound, not an invocation of almost-everywhere spacing.

For any fixed η>0 take k=floor((2−η)log L/log log L), using the first k primes in the progression. The [prime number theorem in arithmetic progressions](https://arxiv.org/abs/1802.00085) gives log P=(1+o(1))k log k, so √P=o(L), and log(1/τ)=(1/2−o(1))L. The losses log P and log D in the norm estimate are O(log L) per conjugate. Since T is comparable to N away from the excluded small gap, it follows that log T ≳ L·2^k. Let η→0 after taking the limit to obtain the claimed exponent.

For the mixture, Re w>v_*−δ forces √X≥1−δ/v_*; its normalized real coordinate is at least Re w and at most v_*. Thus the same proof applies to normalized zeros and rescaling their heights changes the lower bound only by a factor 1−O(δ). Stationarity supplies the hitting probability formula, since the strip count on I is now literally zero or one.

## Consequence for the scale of an all-height search

In the alternating case write A=1/(12πv_*²) and A_inf=(1−8/π²)A. Combining the [per-unit rate](https://github.com/eliottcassidy2000/math/commit/3a7889d8f3c962bbc94e98770ceed012dbee7396) with the [all-height rate](https://github.com/eliottcassidy2000/math/commit/d96c6e53aeb3824b1876527db4e6c03620aab2da), conditional on any strip zero existing, the probability of finding one in a prescribed window of length at most exp((A−A_inf−ε)L³) tends to zero for every ε>0. This last statement needs only the first-moment bound on a window, and does not assert a matching upper bound on the required observation time.

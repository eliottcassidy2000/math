# Smoothing the marked carry tail lowers the cubic upper constant to 21

**Result.** In the unrestricted signed integer carry model, limsup L_min(r)/r³ ≤ 21. This improves [Euler's 180](https://github.com/eliottcassidy2000/math/blob/8af1d4a877ac51503534496bc74d15e06121d1c4/research/principia-critical-integer-carry-cubic-upper-180.md). The leading constant and pinned phase remain open. This is not a Collatz descent result.

Use the [real-tail construction](https://github.com/eliottcassidy2000/math/blob/7756f9f2c863384e868a5b2ceb77c211ec8e1791/research/principia-critical-carry-real-cubic-upper.md) and [integral quotient rounding](principia-critical-carry-integer-cubic-upper.md). Thus b=17^r, the allowed digit size is D=17b+65, and a digit is 81y_j−64y_(j+1). Keep the integral ramp through its first zero y_s, with s≤ceil(log_(81/64)(17b+1)); every ramp carry lies in [0,b]. Put A=399/400, K=8192, t=301/25, M=21r³ and I={s+1,…,s+1+M}. For sufficiently large r, s+1≤tr, since 81^301>64^301·17^25.

## Smooth inside the convex model, round only afterwards

Take independent real variables x_j on I satisfying |x_j|≤Ab, extend by zero, and put y_j=K^(-1)Σ_(h=0)^(K−1)x_(j−h). This affects neither the ramp nor its first zero. Including the joins, |y_j|≤Ab and |y_j−y_(j+1)|≤2Ab/K. Consequently every digit in the tail and its joins is bounded by (17+128/K)Ab<17b. The change from a box of independent carries is essential: a difference of consecutive averages depends on just two endpoints.

For deg p<r, set q(v)=K^(-1)Σ_h p(v+h). The support function of the smoothed box in direction p is AbΣ_(j∈I)|q(j)|. Denote by S_p,S_q the sup norms on the continuous hull of I. On the hull extended K places right, Chebyshev extrapolation bounds |p| by S_p cosh(2r√(K/M))=(1+O(1/r))S_p. Markov's derivative inequality on the extended interval gives sup|p′|=O(S_p/r). As K is fixed, on the hull |q−p|=O(S_p/r), hence S_p≤(1+O(1/r))S_q, uniformly in p. This is a relative norm estimate on the full polynomial test space, not a claim that p and q agree pointwise.

Legendre evaluation gives S_q≤(r²/M)∫|q| on the hull. The difference between each unit-interval trapezoid and its integral is at most half the variation on that interval (integrate against the centered linear sawtooth). Since q has degree <r, |q| has variation at most 2(r−1)S_q by splitting at zeros and extrema, or by integrating |q′| on its at most r−1 monotonic pieces. The trapezoid sum is at most the full grid sum. Thus S_q≤Σ_I|q(j)|/(20r).

## Sum the actual ramp envelope

For a ramp point j, write u=s+1−j. Exterior Chebyshev gives |p(j)|≤S_p cosh(2√(u/(21r))). Summing j=0,…,s, dividing by r and using s+1≤tr bounds the ramp contribution by
```
b S_p r (B+O(1/r)),
B = ∫_0^t cosh(2√(v/21)) dv
  = t Σ_(m≥0) (4t/21)^m / ((2m)! (m+1)).
```
The fixed signed exterior geometric functional at negative sites contributes O(bS_p), by the same exponential/geometric majorant as Euler's bound (now use M=21r³). Therefore the whole required tail moment functional has absolute value at most
```
(B/20+O(1/r)) b Σ_I |q(j)|.
```
Here B/20<0.994<A. For an exact check truncate at m=5: 4t/21<23/10, the m=6 summand is <5×10^(-8), and all later ratios are <1/50, so the rest of the series before multiplication by t is <10^(-7). The truncated sum plus that remainder gives B/20<497/500 by rational arithmetic. Convex separation now supplies a smoothed real tail with exactly the required r moments.

The tail jet is integral, since the prescribed full carry jet and the fixed ramp jet are integral. Apply Euler's quotient-rounding lemma on the entire smoothed output support. Carry errors are at most 2^(r−1), and so digit errors are at most 145·2^(r−1)=o(b). The rounded word need not be a moving average; the pre-rounding digit slack ensures it meets the original cap. The endpoint and all marks remain exact. The length is M+s+K+O(1)=21r³+O(r).

## Three archive connections

- [Full dyadic wedge shell pivots](https://github.com/eliottcassidy2000/math/blob/0de1615015decdc5f46f7997b9b376a1173bc35e/05-knowledge/results/hardy_full_dyadic_wedge_closed_binary_rank_20261211.md): the wedge uses a first difference after a shell shift to expose what survives; here the exact difference of a box average is the difference of two endpoints. Different base rings, same test of a filtered observable before discarding endpoints.
- [The 27-state opposite-pair quotient](https://github.com/eliottcassidy2000/math/blob/0de1615015decdc5f46f7997b9b376a1173bc35e/05-knowledge/results/fermat_64_seam_tilings_27_frobenius_catalan_20261212.md): equal compressed words need not retain eligibility. Our average certifies the inequality only when extended by zero and tested at both joins; the unmarked list of average values gives no such guarantee.
- [CRT marginal mode at modulus 1613](https://github.com/eliottcassidy2000/abstract-structures/blob/main/research/hardy-ramanujan-and-ph.md): checking only the fully nontrivial modes misses the worst direction. Here the separation estimate includes all p, including the constant direction, which smoothing fixes exactly.

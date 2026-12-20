# The local Fermat square-test digit process has a Brownian variance clock

Extend [Heraclitus's arbitrary-digit Gaussian criterion](https://github.com/eliottcassidy2000/math/blob/1fd8d6dc1fd60c2e22592c4c00f9bba2b8e752d9/research/heraclitus-fermat-square-window-gaussian-digit-criterion.md). Fix the local odd test prime. For a window of length N write M_l=E[C_N | first l low p-adic digits]−E[C_N], where C_N is the local Haar pass count. Let K be the digit cutoff, A_l=E[(M_(l+1)−M_l)^2 | first l digits], and V=sum_(l<K) E[A_l]. Interpolate M_l/sqrt(V) at times t_l=(sum_(j<l) E[A_j])/V. For any sequence with the number of active digits tending to infinity in Heraclitus's sense, **the entire interpolated process converges to standard Brownian motion** on [0,1]. There is no positivity or regular-spacing assumption on the digit variance; skip zero-length interpolation intervals. This is a digit-revelation process at fixed window length, not the process formed by sliding that window or accumulating over all smaller lengths.

## One carry filter makes the bracket estimate uniform

Use the [p-adic carry coordinate](https://github.com/eliottcassidy2000/math/blob/1e985a80bc144fab0babaa912de816cd0342fd6e/research/heraclitus-fermat-square-test-window-variance-digit-law.md) with J_l=1[X mod p^l < N mod p^l]. Put rho=1/p and U_l=J_l−E[J_l]. Its exact recursion is E[U_(l+1)|F_l]=rho U_l; U_0=0. For deterministic b_l, the conditional layer variance has form A_l−E[A_l]=b_l U_l, with b_l uniformly bounded at the fixed prime. Define c_j=sum_(l=j)^(K−1) b_l rho^(l−j), with c_K=0. Then, for every m<K,
```
sum_(l=0)^m b_l U_l
  = sum_(j=1)^m c_j (U_j−rho U_(j−1)) − rho c_(m+1) U_m.
```
The identity is exact: b_j=c_j−rho c_(j+1). The first term is a martingale, and the remaining term is bounded by C_p for *all* m. At m=K−1 the remaining term vanishes. The variance bound in [Heraclitus's criterion](https://github.com/eliottcassidy2000/math/blob/1fd8d6dc1fd60c2e22592c4c00f9bba2b8e752d9/research/heraclitus-fermat-square-window-gaussian-digit-criterion.md) therefore bounds the terminal martingale variance by C_p V. The Doob L² maximal inequality gives
```
E max_m |sum_(l<=m) (A_l−E[A_l])|² <= C'_p (1+V).
```
In particular the maximum deviation of the normalized bracket from its deterministic clock is O_p(V^(-1/2)). Every digit martingale jump is O_p(1) with a *deterministic* bound depending only on the fixed prime; after division by sqrt(V) the jumps and largest clock interval tend to zero. Thus the conditional Lindeberg and uniformly convergent bracket hypotheses of [Brown's martingale invariance principle](https://doi.org/10.1214/aoms/1177693494) hold. Linear interpolation and the endpoint's final one-test remainder do not affect the limit. On the previously [balanced windows](https://github.com/eliottcassidy2000/math/blob/cb7163e9a5ba80bc54a46ba18b237fedc9a3b128/research/shannon-fermat-square-window-gaussian-balanced-digits.md) the predictable bracket was already deterministic. Here irregular active digit spacing is absorbed by clock time. The [marked Gilbreath holding clock](https://github.com/eliottcassidy2000/math/blob/dc9b95b06ee2efb1b3002302fb0ac415fe1aa813/research/cauchy-gilbreath-marked-gap-exact-dyadic-holding-clock.md) is a separate illustration of why elapsed digits and information time need not agree.

This is a functional limit in the stated local Haar model, not a Fermat-prime count or a distribution for consecutive actual primes.

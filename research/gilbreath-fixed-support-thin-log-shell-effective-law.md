# Effective thin drift shells for fixed prime support

The [fixed-width shell law](https://github.com/eliottcassidy2000/math/blob/2b30dc5b5561549f9fb1595688aac3b14c1a2290/research/gilbreath-primorial-phase-log-shell-joint-exponent-law.md) gives log-uniform height and independent simplex shares in a fixed log-width window. These laws persist when the width shrinks: write T=log X and take the shell (X exp(−h),X], where 0<h≤1 and **h log T tends to infinity**. This uses only the elementary separation of distinct integer powers and continued fractions. The support stays fixed.

Let p_1,…,p_k be distinct fixed primes with k≥2, a_i=log p_i, W=product a_i, and drift c product p_i^{e_i} with c fixed, e_i≥1. The all-level estimate for t≥2 is
```
# {e≥1 : sum a_i e_i ≤ t}
= t^k/(k! W) − (sum a_i) t^(k−1)/(2(k−1)! W)
  + O(t^(k−1)/log(2+t)).
```
The constant may depend on the full fixed support. The implied constants below may also depend on fixed c and the indicated orthant margin.

## Uniform floor error from one pair of primes

Put α=log p_1/log p_2. If a/b is one of its convergents, with next denominator b', standard continued fractions give |bα−a|<1/b'. The numerator a is O(b). Distinct integer powers p_1^b and p_2^a differ by at least one, so by the mean value theorem for log their log difference is at least exp(−C b). Hence b'≤exp(C' b), with fixed constants. For N rotation terms pick the last convergent denominator b≤√N. Its next denominator exceeds √N, hence b≫log N for large N.

In each complete block of b terms, the rotation differs from a translate of a permuted mesh of spacing 1/b by less than 1/b in circular distance at each matched point (because |α−a/b|<1/b²). For any interval at most O(1) points lie close enough to its endpoints to change membership relative to the mesh. The mesh itself has interval count b times length plus O(1). Thus the interval discrepancy in a block is O(1), uniformly over translations and even for arbitrarily short intervals. Summing complete blocks and a remainder gives
```
sup_I |# {1≤j≤N : {β+jα}∈I} − N |I|| 
  ≪ N/b+b ≪ N/log(2+N).
```
This is uniform in β. Integrating the interval discrepancy gives the same error for the sum of fractional parts relative to N/2, with no Fourier estimates.

For k=2, sum floors of (t−a_1 n)/a_2 over 1≤n≤floor(t/a_1). The unrounded linear sum gives t²/(2a_1a_2)−t/(2a_2)+O(1); subtract the fractional-part sum to get the displayed estimate. For k≥3 sum the previous dimension's estimate at t−a_k n. Sums of powers have the integral term and the negative half-endpoint term, as in the [second-coefficient proof](https://github.com/eliottcassidy2000/math/blob/40e52ee362df4fcd5e08e0f1991f3e513bb5c1ac/research/gilbreath-primorial-signed-entrance-window-second-count.md). The row errors with residual radius at least √t sum to O(t^(k−1)/log t); the smaller radii contribute O(t^((k−1)/2)), including O(√t) bounded-radius terms. This proves the same effective error in all fixed dimensions.

## Shells and conditional shares

Subtract counts at t=T−log c and t−h to obtain
```
# shell = h T^(k−1)/((k−1)! W) + O(T^(k−1)/log T).
```
The absolute error is uniform for 0<h≤1, and the relative error is O(1/(h log T)). In particular a shell with h=(log log X)^−1/2 still has the same leading volume, with relative error O((log log X)^−1/2).

Let u_i=a_i e_i/T be the named shares and Z=(T−log drift)/h the normalized log height inside this shell. For fixed η>0, uniformly over v_i≥0 with sum v_i≤1−η and 0≤z≤1, the conditional probability of u_i≥v_i for every i and Z≤z is
```
z(1−sum v_i)^(k−1) + O(1/(h log T)).
```
Indeed impose the exponent floors, subtract them, and count an upper log subshell of width zh at a shifted outer radius (1−sum v_i)T+O(1). The same absolute error applies, including at widths too small to have a useful relative count individually. Divide by the full shell count once h log T is large. This gives the uniform and simplex factorization over a growing range of local resolutions.

For the primorial entrance problem each activated sign has exactly this form, with its own fixed drift multiplier c. The result counts rational wheel phases, not prime points, and does not estimate how large the fixed-support constants become when the number of denominator primes grows.

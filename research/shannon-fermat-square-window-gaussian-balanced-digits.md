# Gaussian fluctuations on the balanced Fermat square-test windows

In [Heraclitus's Haar square-test model](https://github.com/eliottcassidy2000/math/blob/1e985a80bc144fab0babaa912de816cd0342fd6e/research/heraclitus-fermat-square-test-window-variance-digit-law.md), fix the odd test prime p, and write S_N for the number of passes in a window of N rungs on one matching phase. For N_K=(p^K−1)/2,
```
(S_{N_K} − μ N_K) / sqrt(Var S_{N_K})  ->  N(0,1)
```
in distribution, uniformly over allowed starting rungs. This is a local Haar model on a fixed prime, not randomness of the Fermat numbers or an argument for their compositeness.

## Why the conditional variance is not random on this subsequence

Let a=(p−1)/2. In the digit martingale, after k<K digits have been read, the two possible occupancy counts have remainders a and a+1 mod p, regardless of the preceding path. The formula for the conditional variance depends only on that remainder and the parity of k. Crucially the two values match *at the even depths as well as the odd ones*. Both r(p−r) and the character sum
```
C(E)=sum_{x,y in E} χ(x−y)
```
are unchanged when a cyclic interval E of r residues is replaced by its complement. For the second claim use the vanishing row and column sums of the matrix χ(x−y). The complement is a translated interval of length p−r, and a+1=p−a. The earlier square-slope computation makes translation irrelevant at every node.

Thus at stage k the conditional variance is the deterministic number v_k=V_k(a). Every odd stage contributes μ²(p²−1)/(4p²)>0. The increments are uniformly bounded in absolute value by a constant depending only on p: the common child occupancy cancels and the remaining indicator sum has at most p terms. The terminal unresolved test differs from its conditional mean by at most one.

## Elementary characteristic-function proof

Write σ_K²=Σ_{k<K} v_k, so σ_K² is of order K. For any fixed real t and martingale increment D_k, conditional Taylor expansion gives
```
E[exp(it D_k/σ_K) | previous digits]
  = 1−t²v_k/(2σ_K²) + O_p(|t|³/σ_K³).
```
Conditional centering kills the linear term; the displayed leading term is deterministic. Iteratively condition on the last included digit. The accumulated error is O_p,t(K/σ_K³)=O_p,t(K^(-1/2)) and the deterministic product tends to exp(−t²/2). The at-most-one unresolved tail changes the normalized variable by O_p(K^(-1/2)); its variance is O(1) and it is orthogonal to the resolved martingale increments. This proves the claim. More precisely the same O_p,t(K^(-1/2)) bound applies to the characteristic-function error at each fixed frequency, with constants independent of the start.

This complements the [two-rung correlation kernel](https://github.com/eliottcassidy2000/math/blob/ad2159659151cf8c5de4d7f661a7f74eae35f1a8/research/heraclitus-fermat-higher-valuation-two-rung-correlation-kernel.md), the [named dyadic holding clock](https://github.com/eliottcassidy2000/math/blob/dc9b95b06ee2efb1b3002302fb0ac415fe1aa813/research/cauchy-gilbreath-marked-gap-exact-dyadic-holding-clock.md), and the [guarded-address atlas](https://github.com/eliottcassidy2000/math/commit/a2091d94da3c06b1a62f2b3ef3fc401d05f146c6): retaining the correct digit state turns a correlated collection into a controlled martingale, not an independent sequence of tests.

# A reciprocal carry bound for a Collatz survivor

This sharpens the coefficient conclusion of the [logarithmic parity-window obstruction](collatz-survivors-must-build-logarithmic-drift.md) using an arithmetic feature of the actual orbit rather than the number of candidate parity strings. It also extends the [bounded-strip exclusion](collatz-narrow-boundary-strip-exact-entropy.md). It is not a solution of Collatz.

Let x_t=T^t(n) for the positive shortcut map. Write d_t = s_t log 3 − t log 2, where s_t counts odd sources before time t, and let D_T=max_{0≤t≤T} d_t. Logs are natural. If n≥2 and all d_t are nonnegative, then for every T≥1,
```
D_T ≥ log(1+T/n) − 2/(3n) − (1/9) log(1+3T/(n−1)).
```
In particular D_T ≥ (8/9) log T − O_n(1), or equivalently the largest coefficient multiplier by time T is ≫_n T^(8/9). The same asymptotic inequality holds on any injective positive orbit even without the nonnegative-prefix assumption, though the displayed finite bound then need not hold. The universal constant 8/9 here is a lower bound, not claimed sharp.

**Proof.** The exact multiplicative carry identity is
```
log(x_t/n) = d_t + Σ_(j<t:x_j odd) log(1+1/(3x_j)).
```
A coefficient survivor has x_t≥n. It cannot repeat: a positive cycle must contain an odd step, so its affine return has positive additive term and, at its fixed point, multiplier strictly below 1. Repeating the cycle would eventually give d_t<0. Thus the survivor's first T+1 integer marks are distinct, and one is at least n+T.

The first step of a coefficient survivor is odd. Once any odd step is taken its output is 2 mod 3, and both shortcut branches preserve being a 3-unit thereafter. Hence all odd sources other than the initial one are distinct integers in the two classes 1 and 5 mod 6. In increasing order the j-th of these, indexed j=0,1,..., is at least n+max(0,3j−1) because the alternating spacings are 4 and 2. Bound the initial contribution and the j=0 contribution separately by 1/(3n) each. For the rest use log(1+u)≤u and the decreasing integral of 1/(n−1+3x) from 0 to T. The total log carry before any t≤T is at most
```
2/(3n) + (1/9) log(1+3T/(n−1)).
```
Apply the identity at a time attaining the maximum integer height through T. For a general injective positive orbit use the same count above height 1 (the first odd source is the only possible exception to the 3-unit constraint) and maximum height at least T+1. This gives log carry ≤(1/9)log T+O(1), hence the asymptotic statement.

**What this rules out.** An infinite positive coefficient survivor cannot fit in any drift corridor with upper wall c log t + O(1) for c<8/9. This conclusion concerns the multiplier, not just the maximum observed integer height (the trivial injectivity bound already supplies integer height at least n+T). It uses both the arithmetic spacing of *distinct* occupied odd heights and the exact additive correction from the first-hit model. It gives no upper bound on survivor drift and no reason all symbolic survivors fail to be positive integers.

## Composition with the thin-orbit count: summable carry, and a stronger fence

The independent [thin-orbit ballot bound](https://github.com/eliottcassidy2000/math/blob/7b38a14cd16502c890e604edbd7fc6f373cb99cd/research/collatz-thin-orbit-logarithmic-ballot-improvement.md) gives, uniformly over a nonrepeating positive orbit segment, an upper bound N(X)≪X^H (log X)^B log log X on its visited heights at most X, where H=H₂(log₃2)=0.949955527188... and B≈−0.98621. This is stronger than the elementary spacing argument. In fact, pairing it with the reciprocal carry identity rather than estimating additive error by elapsed time removes a full log T from the error budget.

For any R large enough, sum the reciprocals of visited heights at least R by grouping them in [2^j R,2^(j+1)R). The j-th contribution is at most N(2^(j+1)R)/(2^jR). Summing the geometric decay 2^((H−1)j) against the logarithmic factors gives the uniform tail estimate
```
Σ_(visited x≥R) 1/x ≪ R^(H−1) (log R)^B log log R.
```
In particular the entire reciprocal carry is bounded by an **absolute constant**, independent of the seed and length of any nonrepeating segment. After division by the coefficient multiplier, x_t/(n exp(d_t)) stays between 1 and an absolute constant and is increasing. On an infinite positive survivor this ratio therefore converges; when the seed n is large its limiting log is O(n^(H−1)(log n)^B log log n), since all its marks are at least n. This remains a bound on the carry, not on parity drift.

For the first T+1 distinct vertices choose X=n exp(D_T+C), with C the uniform bound on log carry. Then T+1≪X^H (log X)^B log log X. Inverting the eventual increasing bound (or substituting a trial X with a sufficiently small constant) yields
```
D_T ≥ (1/H) log T − (B/H) log log T
      − (1/H) log log log T − log n − O(1).
```
Thus the fused leading slope in log T is 1/H=1.0526808586..., not 1/H−1. This improvement is a direct consequence of summability, not an improvement to the imported thin-orbit exponent H. Even the weaker September estimate O_ε(X^(H+ε)) with ε<1−H suffices for summability and gives every leading coefficient below 1/H. The same inversion applies to any nonrepeating positive segment starting at n, irrespective of whether its coefficients ever fell below one.

# Bounded-frequency transfer at the Kummer saddle

Notation and hypotheses as in [the hard-conditioned interface](https://github.com/eliottcassidy2000/math/commit/a30fed13f69d756442e656f1ff1a417531ac7921): u=S_α(z), p in [X,2X], p≡5 mod 8, z=o(log log X), and α in a compact subinterval of (0,∞). Let K(t) be the independent Kummer log moment and take the exact model saddle t satisfying K'(t)=u. Then t=2z^α(1+o(1/log z)). Let W=t(B−u), and tilt the actual prime law by exp(t B). Here is the characteristic comparison needed at the scale W=O(1), much smaller than the earlier budget overshoot bound:

    sup_(|ξ|≤T) |E_t^arith exp(iξ W)−E_t^model exp(iξ W)| = o(z^(−1/2))

for every fixed T.

## Complexify only the short prime range

Take a fixed large A so that, uniformly for q>Az, exp(2 t w_q)≤q^ε for a fixed ε∈(0,1/2) chosen also small enough for the Rankin argument. First twist only the budget from q≤Az and put a_q=exp(t w_q)−1. The local twisted coefficient is exp((1+iξ)t w_q)−1 on that range and a_q outside. In absolute value it is majorized by a_q+2·1_(q≤Az). In the small-divisor range d≤D=(log X)^(1/100), the relative error of the uniform Kummer estimate can be taken exp(−c(log X)^b) for some fixed b>0 using the degree/discriminant and exceptional-zero bounds from the moving-tail proof. The absolute model majorant product is at most a bounded multiple of exp(K(t)), because the extra 2 costs at most exp(2 sum_q ρ_q). Therefore the small-divisor error divided by exp(K(t)) is negligible to any polynomial accuracy in z.

In the medium and large divisor ranges use the same positive majorant with Rankin exponent ν fixed sufficiently small. Its log product increases from the untwisted estimate by at most 2 sum_(q≤Az) q^ν/(q−1)=O(z^ν). The middle error is at most exp(−c' log log X+O(z)) relative to exp(K(t)); the large one is even smaller. These are smaller than z^(−m) for each fixed m. The same bounds control the truncation of the independent expansion at d=D. For q>2X the omitted model log moment is negligible to this accuracy by the far-product power bound. Thus normalized characteristic functions for the short twist transfer to polynomially small error, uniformly in ξ. Normalization uses the same untwisted estimate.

## Put the tail back at microscopic resolution

Double the score t w_q only on q>Az, with no phase. Its model log moment increment is bounded by

    sum_(q>Az) ρ_q exp(2t w_q) · t w_q
      ≪ z^α sum_(n>Az) log n / n^(2+α−ε)
      = O(z^(−1+ε) log z) = o(z^(−1/2)).

The modified positive moment also transfers with relative error smaller than every fixed negative power of z: the short-part bound is unchanged, and the far-part Rankin product remains o(z), using ε+ν<min α. The same Chebotarev estimates apply to the modified local coefficients, since they remain nonnegative. Consequently in either tilted ensemble E_t[exp(t B_{>Az})−1]=o(z^(−1/2)). The change to the characteristic function on |ξ|≤T is bounded by T times this expectation (use |exp(i v)−1|≤|v|). Restoring the common deterministic phase exp(−iξtu) gives the comparison.

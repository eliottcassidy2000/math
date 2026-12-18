# The rare-doubling rate error is at most log-Gaussian

Quantify the [all-orders cancellation](https://github.com/eliottcassidy2000/math/blob/72cae9b13625d595db7589d7f10ce2ba9e4d73e8/research/gilbreath-biased-prefix-flat-rare-doubling-rate.md). Let p be the doubling probability and λ(p) the dominant late-stop factor. For L=log(1/p),
```
|λ(p)−(1−p/2)| ≤ exp[−L²/(2 log 2)+O(L)].
```
This is a uniform upper bound, not a lower bound or a fixed sign assertion. In contrast, [the probability of never stopping](https://github.com/eliottcassidy2000/math/blob/704d45f4075d4099973054f8dd544f9a89693b79/research/weil-gilbreath-prefix-biased-survival-dyadic-geometric-budget.md) has a further negative L log L term in its sharp logarithmic estimate. The two quantities are not identified here.

## Optimize truncation only after the cancellations

At the nominal rate put y=e^(−s)=(1−p)/(1−p/2), so s≈p/2. Set j_h=2^h−1 and d_k=∏_(h≤k)j_h. The denominator to be bounded was G(s)=Σ(-2)^k/d_k R_k(s), with R_k(s)=∏r_(j_h)(s) and
```
r_j(s) = [∫_0^1 exp(−st)dt] / [∫_0^1 exp(jst)dt].
```
For any real s₀≥0 and |w|≤c2^(−k), with a fixed small positive c, the ratio of the denominator integral at s₀+w to that at s₀ equals E exp(jwU) for the exponentially tilted variable U∈[0,1]. Its distance from 1 is at most 2j|w|. The numerator has absolute ratio at most exp(|w|). Thus |R_k(s₀+w)| is at most a fixed constant: each real factor is at most one and |w|Σ_(h≤k)(j_h+1) is bounded. Cauchy's estimate yields |R_k^(m)(s₀)|/m!≤C(C2^k)^m, uniformly in s₀≥0.

All derivatives of G at 0 are zero by the dyadic product interpolation. Since d_k≥c₀ 2^(k(k+1)/2), the Taylor remainder after m terms gives
```
|G(s)| ≤ C (Cs)^m Σ_(k≥0) 2^(k(m+1/2)−k²/2)
       ≤ C (Cs)^m 2^((m+1/2)²/2).
```
The last step completes the square and uses a uniformly bounded discrete Gaussian sum. Choose m nearest log₂(1/s). The result is the displayed log-Gaussian bound for G; the local root derivative in w=β/(1−y) stays bounded away from zero, and converting back to λ preserves the upper bound. This argument does not estimate the oscillating sign after cancellation.

## Tilted bulk consequence

The [first-return tilt](https://github.com/eliottcassidy2000/math/blob/d1717ae63e7c23757d5adcee1ff6fbecb3a53ca2/research/gilbreath-bayes-deficit-conditioned-bit-count-clt.md) also distinguishes the rare-doubling input frequency from the frequency q(p) in long resolving prefixes. Under a doubling tilt e^t, the dominant weighted growth is (1−p+p e^t) λ(p e^t/(1−p+p e^t)). Consequently the mean per bit is q(p)=p+p(1−p)(log λ)'(p), and the variance per bit is p(1−p)q'(p). The scaled denominator near w=2 is C^∞ jointly in w,p down to p=0: for fixed derivative order the coefficient derivatives grow at most exponentially in k, dominated by d_k, just as in the flat-root proof. The simple branch therefore differs C^∞-flatly from the nominal λ. It follows to every algebraic order that
```
q(p) = p/(2−p) + O_N(p^N),
variance per bit = 2p(1−p)/(2−p)² + O_N(p^N).
```
These formulas concern the interior of long eventually resolving synthetic prefixes; they do not describe the input bits or an actual prime array.

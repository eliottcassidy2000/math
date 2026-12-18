# The truncated sieve retains the compulsory product at second order

Combine the [quadratic-log-log truncated sieve](https://github.com/eliottcassidy2000/math/blob/49d021e74bf517bdcb775cac7b8dbb87ab8cd215/research/gilbreath-growing-hub-truncated-brun-quadratic-loglog-rarity.md) with the [averaged compulsory-divisor charge](https://github.com/eliottcassidy2000/math/blob/3bfc21704b054283607824e02955d4dbb13b985b/research/gilbreath-full-endpoint-averaged-dilation-rarity.md). This resolves their combined first correction to the quadratic exponent for actual consecutive-prime starts, for this fixed hub shape only.

Let T=log log X, r=ceil(cT) for fixed c>0, K=180r+1, R=60060r, and F_r the mandatory dilation product (log F_r=κr+o(r), κ≈29.339769736). Define a≈3.591121477 by a(log a−1)=1, and

    Λ_* = T − log(a K T) − log log R.

Then the fraction of starting primes below X with at least r dilated cap-291 returns wholly below X is at most

    exp(T − [K Λ_* − r log 108 + log F_r]/2 + o(r)).

Keeping K and r as integers matters here: rounding r changes the exponent by order T. The leading term is still −90c T². The entropy of the entire word and the compulsory divisor both survive at order T. This is a bound on counts, not a longest-run bound or a result on the first Gilbreath boundary.

## Proof

Take L the smallest even integer ≥aKT and let log z=(1−1/T)log X/L. For a fixed word and dilation, every p in (R,z] not dividing the dilation excludes K different residue classes. Put A equal to the sum of these K/p probabilities. Bonferroni up to L bounds starts by X(exp(−A)+e_(L+1))+E. Here e_(L+1) is the elementary symmetric sum of the forbidden probabilities and E≤(L+1)(Kz)^L, from counting the intersection classes on the integers instead of independent probabilities.

For large T, A≤KT since the full reciprocal sum is T−log L−log log R+o(1). Thus e_(L+1)≤(eA/(L+1))^(L+1)≤exp(−KT) by the choice of a. This is negligible compared with exp(−KΛ_*), because T−Λ_*→∞. Also E≤X^(1−1/T+o(1/T)), and multiplying either error by the number of words and the candidate dilation bound below does not change the conclusion. The cutoff z has log log z=T−log L+o(1). Mertens gives the full reciprocal sum Λ_*+o(1), so its error in the exponent is o(r).

For a start above z the dilation is d=F_r v. No prime in F_r lies above R. The surcharge in exp(−A) is therefore bounded on average: for U≥1,

    Σ_(v≤U) exp(K Σ_(p>R,p|v) 1/p)
      ≤ U ∏_(p>R) [1+(exp(K/p)−1)/p]
      = U exp(O(K/R)).

Expand the positive multiplicative weight into squarefree divisors and use floor(U/d)≤U/d. For the product bound use K/R<1, exp(K/p)−1=O(K/p), then sum 1/p² even over all integers greater than R. This gives a bounded surcharge rather than one order-T loss charged to each dilation separately.

There are at most 108^r physical words. For dilations through Y=exp((KΛ_*−r log 108+log F_r)/2), the main union bound is therefore X exp(−KΛ_*+o(r))·108^r·Y/F_r. Beyond Y, disjoint first prime gaps each spend at least Y, giving X/Y. The starts ≤z are negligible as well. Balancing these terms and dividing by π(X) proves the formula. No prime-tuple hypothesis is used.

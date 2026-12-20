# A closed form for unanimous sides in the far reciprocal law

In [Gauss's limiting Cauchy product](https://github.com/eliottcassidy2000/math/blob/e59425553d0fa49143fe6895ff487ca79e1664d6/research/gauss-staircase-far-side-cauchy-product.md), let M count positive reciprocal locations among s probes. Exactly,

    Pr(M=0 or M=s) = 2^(1−s²) / binom(s,floor(s/2))².

Thus the probability is asymptotic to πs·2^(−s²−2s). The radius limit is taken first for each fixed active bank and s.

To prove the identity, write p_s for the probability. Appending index s to the product adds factors from all smaller indices i of opposite parity. Their numerators |s−i| are consecutive positive odd integers and their denominators s+i+1 are consecutive even integers. For s=2k the unsquared quotient is 4^(−k); for s=2k+1 it is 4^(−k)(k+1)/(2k+1). Including the additional factor 1/2 and squaring the quotient gives
p_(2k)/p_(2k−1)=2^(−4k−1) and
p_(2k+1)/p_(2k)=2^(−4k−1)((k+1)/(2k+1))².
These are also the ratios of the displayed formula, since successive central binomial ratios alternate between 2 and (2k+1)/(k+1). Both formulas have p_1=1. The asymptotic follows from Stirling.

Compared to independent fair signs, the additional exact suppression is 2^(−s(s−1))/binom(s,floor(s/2))². The exponent is an ordered-pair count, not an independence claim about pair constraints. This calculation concerns the limiting probe ensemble, not consecutive primes.

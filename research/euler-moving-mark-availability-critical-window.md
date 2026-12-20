# The moving-mark availability threshold has a Gaussian crossover

The [exact availability count](https://github.com/eliottcassidy2000/math/blob/f3a86297b4a48f6e7277ab41daf41a9af44a30c1/research/gilbreath-moving-mark-optimal-bank-availability-threshold.md) gives the threshold at p=1/2. Assume the compulsory star is intact, and let one side of the transition have m vertices. If each optional edge is independently available with probability p_m=1/2+λ/(2√(2m)), for any fixed real λ, then the probability B_m that the side admits a minimum bank satisfies

    √(2m) B_m(p_m) → 4[φ(λ)+λ Φ(λ)],

with φ and Φ the standard normal density and distribution function. Thus the fixed threshold has a window of order m^(−1/2), rather than a discontinuous transition on that scale. For λ=0 it recovers 2/√(πm).

For a direct proof let K be binomial (2m,p_m) and X_m=(K−m)/√(m/2). Divide the reflected term in the exact availability sum by its ordinary binomial coefficient. Then B_m is the expectation of 1[K≥m] times

    1 − (2m−K)(2m−K−1)/[(K+1)(K+2)].

Writing K=m+h, for bounded X_m the ratio's complement, multiplied by √(2m), converges uniformly to 4X_m: the numerator of the difference is (h+1)(4m+2). On all h≥0 the scaled term is bounded by a constant times 1+|X_m|, since the denominator is at least (m+1)(m+2). The second moments of X_m are uniformly bounded, and the binomial central limit theorem gives X_m converging in law to N(λ,1). Uniform integrability gives the limit 4 E[(N(λ,1))_+], whose integral is as displayed.

For the complete bank, with m and m' both growing and m'/m→r>0, choose the same availability probability p_m on both sides. Under the compulsory-star assumption the two sides use disjoint edges, hence the product law yields

    √(mm') P(full bank survives)
      → 8 [φ(λ)+λΦ(λ)] [φ(λ√r)+λ√r Φ(λ√r)].

This is a model for query availability before choice, not a statement about actual prime-gap statistics.

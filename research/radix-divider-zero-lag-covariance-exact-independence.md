# A silent divider lag is actually independent

Use the [arbitrary radix-divider lag formula](https://github.com/eliottcassidy2000/math/blob/81f1295baf502b1b7b15ff195747fb8240a974b9/research/radix-divider-noncoprime-exact-finite-lag-covariance.md), with a uniform starting remainder and independent uniform base-b digits. At delay t, put g=gcd(d,b^t), D=d/g, B=b^t/g, G=gcd(D,b), and L=B mod b. Then

- Every directed lag covariance is nonnegative.
- It vanishes **exactly** when L=0 or G=b. In either case the two individual digits at that lag are independent, not merely uncorrelated.
- The strictly positive lags form a consecutive interval. Its first endpoint is the least t≥0 for which b does not divide d/gcd(d,b^t); its last endpoint is the least t≥0 for which gcd(d,b^(t+1)) has absorbed the entire part of d supported on primes dividing b.

For example, in binary with d=20 the interval has just t=2; in base six with d=18 it is t=1,2. The result is pairwise along specific lags, not a claim that the two entire streams become independent.

## Positivity from prefix imbalance

Use h(y)=floor(y/G) on y=0,…,b−1, subtract its mean h_bar, and periodically extend that centered function. Let F(x) be its prefix sum through x−1 for x in [0,b], extended b-periodically to all integer addresses. The inner L-term sum in the lag formula, after harmless centering, is F((a+1)L)−F(aL), for input digit a: the window begins at aB≡aL. With μ=(b−1)/2, summation by parts gives the exact positive expression

    Cov(e_i,q_(i+t)) = G/(b D B) · Σ_(a=1 to b−1) [−F(aL)].

The boundary terms vanish because F(0)=F(bL)=0. If G<b, the list h is nondecreasing and nonconstant, so each proper nonempty prefix has average strictly below the full average. Thus F(x)<0 at each x=1,…,b−1. This proves strictness whenever L≠0; the a=1 summand already witnesses it.

For L=0 the offset y in the coset calculation is uniform mod b regardless of the input a, giving independence. For G=b one has D=bD₀. The output at a fixed offset y=0,…,b−1 is floor((y+bj)/D)=floor(j/D₀) for uniformly chosen j=0,…,D−1, hence the output distribution is uniform regardless of y or a. Conversely independence implies zero covariance. The first and last endpoints follow from two monotone divisibility checks: G=b is the condition that b divides D; L=0 is the condition that b divides B. In prime exponents, b divides B at t precisely when (t−1)v_p(b)≥v_p(d) for every p dividing b. Thus the last positive position is m=max_(p|b) ceil(v_p(d)/v_p(b)), including m=0 for the coprime case. At that t, G<b because the whole b-supported part has already been absorbed.

This repackages the signed lag sum as an ordered prefix imbalance: the cancellation is only a collapsed residue register, never cancellation of positive and negative covariances. It does not yield a new optimal Mondrian geometry theorem.

# All minimal triples hidden by the Gilbreath gate syndrome

In [the full-source first syndrome](https://github.com/eliottcassidy2000/math/blob/5e040ec2cbed39f7fec3a86bac172f7ef83e5045/research/nemenyi-gilbreath-full-source-pascal-gate-syndrome.md), a visible gate (h,i) gives the binary vector z^i(1+z)^h. The [recent consecutive-prime example](https://github.com/eliottcassidy2000/abstract-structures/blob/fd27e692789a96ec7c73e32929a978cbeddeab02/abstract-concepts/gilbreath-actual-prime-three-gate-syndrome-collision.md) realizes one collision between three such gates. The formal syndrome has a complete classification of its three-gate collisions:

    (h,i), (h,i+d), (h+d,i),  d=2^s,
    with d a set bit of n−h and i a submask of (n−h)−d.

These are precisely dyadically enlarged copies of the elementary right triangle; there are no oblique triples. In particular at height n=2^k+1 the number of triples is exactly k·3^(k−1). This counts all unordered triples of individually visible gates, not prime-realizable ones.

## Proof

Three distinct binary monomials of the form z^i w^h, w=1+z, can sum to zero only if the minimum z-valuation i and minimum w-valuation h each occur twice. For example, if the minimum z-valuation occurs once or three times, divide by the minimum power and evaluate at z=0; the answer is 1, not zero. The two minimizing pairs cannot be identical, since then two columns have identical (i,h). Hence they share one corner and the other two terms extend one coordinate each. Factor the corner, leaving 1+z^a+(1+z)^b=0 with positive a,b. Degree comparison gives a=b. Lucas's theorem now gives a=b=2^s, since all interior binomial coefficients must be even.

To enforce visibility, put m=n−h. The three tests are i subset m, i+d subset m, i subset m−d (all are binary submask tests). If i contains bit d, so does m by the first test, but subtracting d would remove it, violating the third. Thus i omits that bit. Adding d to i sets exactly that bit, hence m must contain it, and all three tests then amount to i subset m−d. For fixed m with r one-bits there are r·2^(r−1) triples. At n=2^k+1 the eligible m run from 0 through 2^k−1, so differentiating (1+x)^k at x=2 gives k·3^(k−1).

This links [the dyadic carry atlas](https://github.com/eliottcassidy2000/math/blob/9aa3bdaa4229706247475186577b9918d96fc889/research/euler-gilbreath-carry-atlas-by-row-and-word.md) and [the all-precision chain expansion](https://github.com/eliottcassidy2000/math/blob/67ff52470dd860d5fb887764d829d7685113dc98/research/weil-gilbreath-one-site-all-precision-gate-chains.md): Lucas dictates exactly which three gates can hide at the first precision. It does not imply they hide at the next precision, and it does not assert all the triples are realizable on primes.

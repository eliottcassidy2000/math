# The first physical corner already encodes the whole prime bank

In the [physical star inverse](https://github.com/eliottcassidy2000/math/blob/2b7f908baf3839d1f25d92495c30cf1864324c13/research/mixed_prime_physical_star_inverse_unknown_offset_without_saturation_20261214.md), the observed integer function is Y(c)=b+H C(c), with unknown constant b and H=2^(s−1)P, P the product of the distinct sheet primes. There is an exact alternative to the smaller-prime tail queries: **compute P at the first corner, then factor it.** This uses O(log p₁) exact evaluations regardless of the other prime sizes or of rank (except rank one, which needs only the initial slope). The price is integer factorization, not a claim of polynomial-time factoring.

Let m=Y(1)−Y(0), and, at the first positive curvature jump c=p₁, let J=Y(p₁+1)−2Y(p₁)+Y(p₁−1). For s≥2 the exact relations are

    m=P(s+1−2^(s−1)),    J=P(s−1).

The first corner is found by doubling and binary search on departure from the initial affine segment. The ratio m/J strictly decreases with s starting at s=2, as proved in the cited inverse. Thus s is determined and P=J/(s−1). Unique factorization gives the whole sheet bank, including the largest, without any more center probes. The offset follows from b=Y(0)−2^(s−1)PΣp_i. A positive prime m certifies rank one; at rank two m is a product of two distinct primes; at rank three it is zero; at larger ranks it is negative. In the positive composite case one can already factor m and skip searching for the corner.

There is a simpler constant-query lane when a prior domain fixes the smallest sheet, for example p₁=2: Y(0),Y(1),Y(2),Y(3) suffice at every rank. Likewise, if an instrument guarantees additive error strictly below 1/2 in physical units and the offset is integral, round each observation before decoding. With arbitrary real offset, use errors strictly below 1/4 per reading, round each difference Y(c)−Y(0), and retain the offset only to the instrument's precision. This error distinction is independent of rank: the physical curve differences are integers, not the normalized dyadic fractions.

The two inverses optimize different resources. The tail decoder avoids factoring at the cost of more adaptive observations and subset bookkeeping; the first-corner decoder avoids all later observations and reduces the remaining cost to factoring a squarefree integer. Neither route works with an arbitrary scale independent of the actual bank product.

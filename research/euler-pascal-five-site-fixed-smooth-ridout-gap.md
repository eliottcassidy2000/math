# Fixed-smooth bases have a power gap in every five-site branch

Fix a finite set S of odd primes. If all prime factors of the odd base q belong to S, every non-reflected shortest five-site antidiagonal tie satisfies, for each ε>0,

    Δ=4h/3−s ≳_(S,ε) q^(1/7−ε),   h=(q−1)/2.

If q is a power of one prime from S, the exponent improves to **1/3−ε**, including q=3^r. The thresholds are ineffective. This covers the seven irrational central branches, not just the rational one. It strengthens the [logarithmic pointwise gap](https://github.com/eliottcassidy2000/math/blob/2dc90de911f1b7c4e4d4d68a0e1d702cda1f69ec/research/euler-pascal-central-edge-effective-log-gap.md) on a restricted set of bases; it is not an all-base power bound.

## Retain an inverse denominator, not only a large divisor

If an endpoint is small, the [endpoint square-root theorem](https://github.com/eliottcassidy2000/math/blob/f49bd79e1bb7867a5b9e846a9800fe1b0f2f4c4e/research/pascal-five-site-endpoints-square-root-gap-all-bases.md) is stronger. Otherwise at the subroot scale use central-2 coordinates and M=1+|Δ|. Let R,T,W be the three nonzero integer offsets of size O(M) in the [joint primary-slot allocation](https://github.com/eliottcassidy2000/math/blob/fa2d9c8aa5866d7fc60455db458c52da822a3bce/research/pascal-five-site-unitary-divisor-bank-gap.md). That argument gives a factorization of Q=q/gcd(q,RTW) into two coprime factors dividing the two large odd digits, respectively. In particular one of the digits, z, is divisible by a divisor g≥√Q≫√q/M^(3/2). The reduced denominator B of 2z/q therefore satisfies

    B ≪ sqrt(q) M^(3/2).

If q is a single prime power, Q also is a prime power. The [pairwise offset relations](https://github.com/eliottcassidy2000/math/blob/13f1fc926239c67fdd8991c1fd60a0a886a2f53c/research/shannon-pascal-five-site-largest-prime-power-gap.md) make gcd(q,RTW)=O(M), and the unsplit residual Q belongs to one odd slot. Thus in this case B≪M.

## The gain from keeping the prime support

The normalized trace estimate and the simple roots of the [eight quantized quadratics](https://github.com/eliottcassidy2000/math/blob/dfcbbb0d1091fac038feb1af7ce07d13be023f3a/research/pascal-five-site-prime-power-edge-multiscale-gap.md) put the marked fraction within O(M²/q) of its selected limit α: one of u_H or 4/3−u_H. This is a *finite* list. The reduced denominator B is odd and S-smooth. If the limit is rational, it is 1/3 or 1, impossible as the even numerator over an odd denominator being marked here; the ordinary rational separation gives distance ≳1/B. If the limit is irrational, [Ridout's restricted-denominator approximation theorem](https://doi.org/10.1112/S0025579300001182) gives |2z/q−α| ≳_(S,η) B^(−1−η) for any fixed η>0. This follows in the p-adic formulation by taking the product of the denominator norms over S, which is 1/B. Finitely many exceptional approximants can be absorbed into the constant because their distances to an irrational α are positive.

Combine both cases to obtain q≪M²B^(1+η). For general S the denominator bound gives

    q^((1−η)/2) ≪ M^((7+3η)/2),

hence M≫q^((1−η)/(7+3η)). On a pure prime power it gives M≫q^(1/(3+η)). Taking η sufficiently small proves the two claimed exponents; the uniform upper edge bounds negative Δ, so the same lower bounds hold for Δ for sufficiently large q. This concerns formal carry words, not actual prime gaps.

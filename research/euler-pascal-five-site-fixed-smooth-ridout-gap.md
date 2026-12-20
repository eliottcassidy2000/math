# Fixed-smooth bases have a power gap in every five-site branch

Fix a finite set S of odd primes. If all prime factors of the odd base q belong to S, every non-reflected shortest five-site antidiagonal tie satisfies, for each ε>0,

    Δ=4h/3−s ≳_(S,ε) q^(1/6−ε),   h=(q−1)/2.

Moreover if P is the largest primary factor p^v exactly dividing q, then Δ+O(1) ≳_(S,ε) P^(1/3−ε). This gives **1/3−ε** in pure prime-power bases, including q=3^r, and interpolates with the all-fixed-support bound. The thresholds are ineffective. This covers the seven irrational central branches, not just the rational one. It strengthens the [logarithmic pointwise gap](https://github.com/eliottcassidy2000/math/blob/2dc90de911f1b7c4e4d4d68a0e1d702cda1f69ec/research/euler-pascal-central-edge-effective-log-gap.md) on a restricted set of bases; it is not an all-base power bound.

## Retain an inverse denominator, not only a large divisor

If an endpoint is small, the [endpoint square-root theorem](https://github.com/eliottcassidy2000/math/blob/f49bd79e1bb7867a5b9e846a9800fe1b0f2f4c4e/research/pascal-five-site-endpoints-square-root-gap-all-bases.md) is stronger. Otherwise at the subroot scale use central-2 coordinates and M=1+|Δ|. The two even magnitudes have gcds with q bounded respectively by the nonzero offsets T=6b−q and R=q−2d, both O(M). Since q divides abde, one of the two large odd digits z has gcd(z,q)≫sqrt(q)/M. Thus the reduced denominator B of 2z/q is O(M sqrt(q)), as in [Shannon's fixed-support bound](https://github.com/eliottcassidy2000/math/blob/e46f0d27e5bbf6402c04e02baba585e7607a6ddf/research/shannon-pascal-five-site-fixed-prime-set-ridout-gap.md).

There is a second choice of z. For the largest primary factor P, the [pairwise offset relations](https://github.com/eliottcassidy2000/math/blob/13f1fc926239c67fdd8991c1fd60a0a886a2f53c/research/shannon-pascal-five-site-largest-prime-power-gap.md) make gcd(P,RTW)=O(M). The unsplit residual primary part belongs to one odd slot by the [joint allocation theorem](https://github.com/eliottcassidy2000/math/blob/fa2d9c8aa5866d7fc60455db458c52da822a3bce/research/pascal-five-site-unitary-divisor-bank-gap.md). Thus for this z, B≪qM/P. The two marked slots need not coincide; each satisfies the same approximation inequality below.

## The gain from keeping the prime support

The normalized trace estimate and the simple roots of the [eight quantized quadratics](https://github.com/eliottcassidy2000/math/blob/dfcbbb0d1091fac038feb1af7ce07d13be023f3a/research/pascal-five-site-prime-power-edge-multiscale-gap.md) put the marked fraction within O(M²/q) of its selected limit α: one of u_H or 4/3−u_H. This is a *finite* list. The reduced denominator B is odd and S-smooth. If the limit is rational, it is 1/3 or 1, impossible as the even numerator over an odd denominator being marked here; the ordinary rational separation gives distance ≳1/B. If the limit is irrational, [Ridout's restricted-denominator approximation theorem](https://doi.org/10.1112/S0025579300001182) gives |2z/q−α| ≳_(S,η) B^(−1−η) for any fixed η>0. This follows in the p-adic formulation by taking the product of the denominator norms over S, which is 1/B. Finitely many exceptional approximants can be absorbed into the constant because their distances to an irrational α are positive.

Combine both cases to obtain q≪M²B^(1+η). The first denominator bound gives M^(3+η) ≳ q^((1−η)/2), as in Shannon's note. The second gives

    M^(3+η) ≳ P^(1+η)/q^η.

To deduce the claimed primary-factor bound, if P≤sqrt(q), the first bound already suffices, taking η sufficiently small relative to ε. If P>sqrt(q), use q<P² so the second bound gives M≳P^((1−η)/(3+η)). Again choose η sufficiently small. The uniform upper edge bounds negative Δ, so the same lower bounds hold for Δ up to a constant. This concerns formal carry words, not actual prime gaps.

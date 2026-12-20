# A one-sixth-power five-site gap on every fixed prime set

Fix any finite set S of odd primes. For odd bases q supported on S and any ε>0, the non-reflected shortest five-site antidiagonal tie satisfies

    Δ + O(1) ≳_(S,ε) q^(1/6−ε),   Δ=4h/3−s, h=(q−1)/2.

This applies to the central irrational profiles even when q has a divisor close to √q and no primary factor above √q. The constant from the argument is ineffective. “Fixed prime set” does not mean a set of small size allowed to vary with q.

## Combine the two modulus banks with restricted-denominator approximation

Use the [central-2 profile](https://github.com/eliottcassidy2000/math/blob/86ddebf6a5e385af86fd842c717fdae30ae457e8/research/pascal-five-site-subroot-central-profile-quantization.md), with M=1+|Δ|. It suffices to consider a sequence below square-root scale. The [endpoint square-root bound](https://github.com/eliottcassidy2000/math/blob/f49bd79e1bb7867a5b9e846a9800fe1b0f2f4c4e/research/pascal-five-site-endpoints-square-root-gap-all-bases.md) removes both endpoints, and the [rational central branch](https://github.com/eliottcassidy2000/math/blob/01d57a6c25a74f5c8a2dc0c5fde3e02cb3f556f3/research/cauchy-pascal-five-site-prime-power-concentration-and-rational-gap.md) already has an effective q^(1/6) gap without the restriction on q.

The exact trace gives q | abde. The two even slots have gcd(b,q)≤|6b−q|=O(M) and gcd(d,q)≤|q−2d|=O(M), with both offsets nonzero. Since the four gcds together cover each prime power to at least its q-valuation, at least one of gcd(a,q), gcd(e,q) is ≳√q/M. Reduce x=2a/q or x=2e/q at that tagged slot. Its reduced denominator B divides q and is O(M√q). By the [quantitative trace estimate](https://github.com/eliottcassidy2000/math/blob/dfcbbb0d1091fac038feb1af7ce07d13be023f3a/research/pascal-five-site-prime-power-edge-multiscale-gap.md) and the simple root in each of the seven irrational profiles, x is within O(M²/q) of a member α of a finite list of fixed quadratic irrationals.

[Ridout’s restricted-denominator theorem](https://doi.org/10.1112/S0025579300001182) gives |x−α| ≳_(S,η) B^(−1−η) for each η>0, as all prime factors of B are in S. Equivalently use the finite-exception statement and absorb those finitely many reduced fractions into the positive constant. Hence

    M^(3+η) ≳_(S,η) q^((1−η)/2).

Taking η sufficiently small proves the asserted exponent. This is where dividing by the marked gcd matters: applying the same approximation theorem with the unreduced bound B=q would not give a growing gap. Neither the largest-prime-power bound nor the [near-root divisor gap](https://github.com/eliottcassidy2000/math/blob/7ae6f3446a81d6beddf2d5f0a3ded6b55bb9deb9/research/littlewood-pascal-five-site-divisor-gap-prime-power-block.md) alone covers all such fixed-prime-set bases. The proof concerns the formal tie, not prime adjacency.

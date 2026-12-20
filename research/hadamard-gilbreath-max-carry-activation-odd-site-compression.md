# All maximal-carry activation parities reduce to odd prime sites

The [one-slot witness with all 17 mod-4 marks fixed](https://github.com/eliottcassidy2000/math/blob/9c469857711c8abdf3075f83a551a394ad90e025/research/fermat-gilbreath-third-carry-all-mod4-one-slot.md) separates two things: whether a top fold's input is odd, and its sign if odd. The first part has an exact dyadic compression. It does not need the even-indexed prime marks at all.

Let N=2^k, k≥2. Start with N integer half-gaps and take N−1 successive absolute differences to the apex. In the exact fold expansion, a slot with remaining propagation width w and index i has weight ±2 binom(w,i), where 0≤w≤N−2. Call max-layer activation the parity of that slot's input before taking its absolute value, at slots with v₂(binom(w,i))=k−1. An even input prevents that slot from contributing modulo 2^(k+1), whatever its sign.

**Exact compression.** There are 3^(k−2) max-layer slots. Their activation map on half-gap parities has rank 2^(k−1)−1. In terms of odd starting entries p₀,…,p_N, its output determines, and is determined by, the residues mod 4 on p₁,p₃,…,p_(N−1) up to a simultaneous addition of 2. At N=16 this gives seven independent bits for nine slots. It is only an activation code: the sign-dependent layer can still differ on genuine consecutive primes with all marks held fixed.

## Proof

Identify a binary linear query on half-gap parities with its polynomial in x, where x^j reads gap j. Modulo 2 the absolute signs disappear. Thus the slot (w,i) reads x^i(1+x)^(N−1−w).

A binomial at width w≤N−2 has valuation k−1 exactly when the addition i+(w−i) carries at all of positions 0 through k−2. This forces w even with top bit one, i odd with top bit zero. At internal positions, a one of w forces the two summands to have one each, while a zero of w permits either orientation of a one and zero. At the lowest position both bits are one; at the top both are zero. Writing m=2^(k−2), every slot therefore has

    w=N−2−2u,  i=1+2v,
    0≤u≤m−1,  v=(m−1)−s for a bit-submask s of u.

This counts sum_u 2^popcount(u)=3^(k−2) slots. Put y=x². Their queries are x(1+x)y^v(1+y)^u, so they all use only the disjoint adjacent-pair queries x^(2j+1)(1+x), j=0,…,2m−2.

They span all those pair queries. In the y-polynomial space of degree at most 2m−2, the u=m−1 row includes all y^v(1+y)^(m−1), v=0,…,m−1. These are a basis of the multiples of (1+y)^(m−1) in that degree range. Also v=m−1 is allowed for every u. Its columns y^(m−1)(1+y)^u for u=0,…,m−2 form a basis modulo (1+y)^(m−1): the first factor is a unit there. Combining gives rank 2m−1. For m=1 the quotient has dimension zero and the same conclusion holds.

For half-gaps (p_(j+1)−p_j)/2, the disjoint pairs are just (p_(2j+3)−p_(2j+1))/2. Integrating this chain modulo 2 reconstructs precisely the odd sites' mod-4 marks up to a common flip.

At N=16 the row-major slot numbers 0,…,8 have two independent activation relations, with supports {1,2,3,6} and {1,2,4,7}, using zero-based slot numbering. Their sum is the third nonzero relation. These relations do not say that fold signs agree there. The activation rank and compression hold even on non-prime integer tapes; they are not a claim about the Gilbreath left wall.

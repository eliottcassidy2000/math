# The first 2s bits of the central transport remainder

Use the notation of the [sharp central-difference theorem](https://github.com/eliottcassidy2000/math/blob/5c1a75194298278a9082dd99c80ea9f2fa4437ad/research/paley-all-central-difference-uniform-trace-bits.md). For d=2m+1, s>=1 and 0<=k<=m define Q=(m+k)!/(m-k)!, K=s(2k+1)+v2(Q), and U=d(-q)^(m-k) Q/2^v2(Q), an odd integer. For all integer x the remainder R after fitting inputs 1,...,k satisfies the stronger register

    R(x)/2^K = U [1 + 2^(2s-1) e] binomial(x+k,2k+1) mod 2^(2s),

where e is the parity of ((m+k+1)(m-k)/2)(k+2). In particular the first correction to the leading unit is absent when k is even or when 4 divides (m+k+1)(m-k).

Proof: only c_k survives at this depth, since K_(k+1)-K_k >=2s+1. The leading monomial in its finite difference contributes 2^K U by telescoping the exact monomial ratio. By the previous multinomial bound all terms at offset u>=2 have extra valuation at least (2s-1)u>=2s. The first higher monomial has central finite difference divided by (2k+1)! equal to the sum of the squares of 1,...,k+1: subtract the monic central factorial x product_(i=1)^(k+1)(x²-i²) from x^(2k+3), which leaves this leading coefficient in degree 2k+1. Multiply by the monomial ratio. Its relative correction is

    2^(2s) (m+k+1)(m-k)(k+2)/(-12q).

The odd factor -3q is immaterial at the last bit, giving the stated e. At k=m the above correction is identically zero, consistently with the absence of higher terms.

This is an exact uniform transport for inherited finite-field traces, not a statement about new anchors or global rank.

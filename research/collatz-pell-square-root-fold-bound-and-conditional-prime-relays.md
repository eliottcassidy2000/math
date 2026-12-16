# A square-root bound on folded Pell relays, and the precise abc transfer

The [two-prime-power relay theorem](https://github.com/eliottcassidy2000/math/blob/a11301594df2520659abc7874c2d43d866a28fa5/research/collatz-pell-universal-two-prime-power-unshifted-relay.md) left a precise question: can the full cyclotomic factor be replaced by its radical, so that only residue-field reads are needed? A new elementary bound shows that a common reflection center can occupy **less than seven times the square root** of that integer. This gives a shallower unconditional relay, and a conditional prime-only conclusion from **ordinary rational abc**, with no number-field version needed.

Keep U=5+2√6, q an odd prime in the fixed square-join relay tower, m=(q−1)/2, U^j=A_j+D_j√6, and S=A_m+3D_m. For a centered exponent −m≤c≤m, put I_c=[√6]((7+2√6)U^c), the same signed conjugation coefficient as before. Then
`
                  gcd(S,I_c) < 7 √S .
`
Every shared reflection on a divisor of S forces that divisor to divide I_c. This strengthens the former assertion that the shared divisor cannot be all of S.

## Two complementary views of the same gcd

The direct real estimate is |I_c|<3 U^|c|. No I_c is zero, since (7+2√6)U^c could then only be the rational integer ±5 by its norm, contradicting integrality of U^c. On the other hand D_m is prime to S, by A_m²−6D_m²=1. For c≥0 write j=m−c and a+b√6=(7+2√6)U^(−j). Then
`
                 I_c=a D_m+b A_m ≡ (a−3b) D_m   (mod S).
`
For c≤0 take j=m+c and a+b√6=(7+2√6)U^j. The analogous coefficient is (−a−3b)D_m mod S. In both cases the small linear combination is nonzero (a=±3b would give norm 3b²=25) and has absolute value less than 16 U^j: use the two real embeddings and (7+2√6)+(7−2√6)=14. Thus the same gcd is bounded by the minimum of 3 U^|c| and 16 U^(m−|c|). Their geometric mean is √48·U^(m/2)<7√S, since S=Σ_{−m}^m U^j>U^m.

## Unconditional depth saving

If S=Π p^a, keep only p^(floor(a/2)+1) at each prime. Their product is at least √S·√rad(S), hence larger than 7√S for the primes in the tower (every p≥2q−1). They cannot all share a reflection center. So either one of these shorter prime-power reads is injective, or two retain different centers. This guarantee uses at most **half the original depth plus one** at each prime, rather than the full p^a. The earlier field-square argument still applies: in a distinct-phase collision both coordinates are units, so matching their squares modulo the retained power is exactly a signed reflection. Nothing here claims to recover *extra* p-adic exponent digits beyond the original q phases.

## A rational abc consequence, conditional only

If rad(S)>7√S then the exact same proof uses no prime powers at all: one prime is unfolded or two primes have different centers. The rational abc implication is particularly simple. Define R=A_m+2D_m. The common Pell frame yields the integer identity
`
                     1 + 2S² = 3R².
`
Indeed the cross terms cancel and the difference is A_m²−6D_m²=1. The three terms are pairwise coprime and R is of order S. Apply the ordinary abc inequality to this triple:
`
 S² ≪_ε rad(6SR)^(1+ε) ≪_ε (S·rad(S))^(1+ε).
`
Thus rad(S)≫_ε S^((1−ε)/(1+ε)). Under rational abc, take any ε<1/3; for all sufficiently large q the radical clears 7√S. This would give arbitrarily long **prime-only**, same-seed raw-read relay chains starting beyond an unknown threshold, using at most two primes per link. It would not give one unfolded prime at every link, an effective initial threshold from qualitative abc, or a proof of abc itself.

This is a genuine distinction between marked depth and prime support, proved inside the Pell relay setting rather than inferred from cross-prime analogies. It leaves the unconditional prime-only conclusion open.

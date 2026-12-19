# A quartic-residue filter on the lone Pell kernel prime (#935)

On the remaining twice-prime rail, write α=1+√2, α^d=q_d+P_d√2, and require q_(4j)=p z² with p an odd prime. See the [rail reduction](https://github.com/eliottcassidy2000/math/blob/2156e88ea67698a925a8a25736e4170dfab64d17/research/littlewood-erdos935-twice-prime-kernel-remaining-pell-rail.md) and [kernel-prime initial-depth criterion](https://github.com/eliottcassidy2000/math/blob/14df092d01c26bbed7d879b8941bd8d89faadf4b/research/littlewood-erdos935-twice-prime-rail-exceptional-initial-depth.md).

**Exact necessary condition.** The lone prime must satisfy 2^((p−1)/4) ≡ (−1)^j mod p. In particular the pure dyadic indices j>1 can use only primes at which 2 is a fourth power. This is a test on the moving prime, not a test on possible prime factors of the index j.

Put u=q_(2j), so q_(4j)=2u²−1 and u≡(−1)^j mod 4. The order condition on α already gives p≡1 mod 16. The squareclass identity and quadratic reciprocity therefore give

    (u/p) = (u/q_(4j)) = (q_(4j)/u) = (−1/u) = (−1)^j,

where denominator u may be composite and its symbols are Jacobi symbols. Euler's criterion and u²≡1/2 mod p give (u/p)=u^((p−1)/2)≡2^(-(p−1)/4) mod p. The right side is its own inverse because 2 is a square mod p.

The general read goes through every smaller prefix q_d with d | 4j and q_d coprime to the center. For even d and even m=4j/d the center is T_m(q_d)≡(−1)^(m/2) mod q_d, so its character on p is exactly ((−1)^(m/2)/q_d). For odd d, α^(2d)≡1 mod q_d in the integral quadratic ring, by the Pell norm −1 identity; thus q_(4j)≡1 mod q_d and the character is +1. This uses the *entire* squareclass assumption and is not a statement for arbitrary prime divisors of the center.

In either split residue embedding, v₂(ord_p α)=4+v₂(j) when p|q_(4j). Thus the sign test is computable without the index: require the quartic symbol to be −1 at order depth 4 and +1 at all higher depths. A sieve through 2,000,000 had 12,443 primes passing the order-depth filter; the new check rejects **6,190**. At depth four it rejects 1,544 of 6,223 (first 1153); at higher depths it rejects 4,646 of 6,220 (first 97). Examples q_4=17 and q_8=577 pass with opposite signs. The replay uses repeated squaring of (1,1) in (Z/p)[a]/(a²−2), starting with the odd part of p−1 to get the order depth, and ordinary modular exponentiation of 2 for the sign. The finite screen is separate from the earlier depth screen and is not a proof ruling out the remaining primes or settling #935/#367.

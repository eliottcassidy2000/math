# Exact odd-prime decoder for a single length-two valuation in a Collatz packet

The [three-letter 27/16 decoder](https://github.com/eliottcassidy2000/math/commit/94c0120f375b4004d59d6ac7c04ba0c5d5b9672f) treats words of three-letter blocks. Here the alphabet is different: in a packet of r>=2 accelerated odd steps, prescribe exactly one valuation 2 and let all the other valuations be 1. The unknown is its position j (one-indexed); all packets use denominator 2^(r+1) and slope 3^r/2^(r+1). For any fixed common starting mark, this gives an exact local reading budget for the full r-way ambiguity, without enumerating packets. Distinct valuation words are alternatives on different dyadic cylinders, not alternative actual trajectories from the same integer.

Let c_j be the numerator of the constant offset. A single swap of the valuation 2 from j to j+1 changes only the term at step j+1, by 2^j 3^(r-j-1). Summing these differences gives, for j<k,

    c_j-c_k = 2^j 3^(r-k) (3^(k-j)-2^(k-j)).

The common starting term cancels. For prime 3 the exact pair-depth is r-k, so the smallest distinguishing power is 3^(r-1). This is sharp on the first two positions.

For any odd prime p other than 3, let h be the multiplicative order of 3/2 modulo p, and let w=v_p(3^h-2^h). The whole relation, not just the separating modulus, is

    positions j,k agree mod p^e iff j≡k mod [h p^max(0,e-w)].

Indeed if h does not divide k-j then the parenthesized factor is a unit. Otherwise the odd-prime lifting identity makes its valuation w+v_p((k-j)/h). This is a nested quotient of the marked position line: a fixed cyclic clock, followed by one base-p digit at each live depth. Every fiber is an exact arithmetic progression truncated to [1,r]. The sharp read is the first e with h p^max(0,e-w)>=r; equivalently e=1 for r<=h, otherwise e=w+ceil(log_p(r/h)).

Examples: (p,h,w)=(5,4,1) since 3^4-2^4=65, (7,6,1) since 3^6-2^6=665, and (11,10,1) since 3^10-2^10=58025. Thus the 11-chart reads the position modulo 10 at depth 1, modulo 110 at depth 2, modulo 1210 at depth 3. A length-111 packet is exactly where the depth-2 decoder first aliases. This clock, for placement, differs from the [11-adic duration clock](https://github.com/eliottcassidy2000/math/commit/4d15f00c7c8c4655d002ddc364b6aca8e6d4d6ed) that reads repetition of one named block.

A bank of primes different from 2 and 3 reads position modulo the least common multiple of their clock lengths, exactly. For instance 5 and 11 at depth one have clocks 4 and 10, hence jointly separate precisely up through 20 possible positions, not 40. One joint second-layer query extends this to 100 with 5 or 220 with 11. No start needs to be moved for any of these comparisons.

Archive comparisons:
- [Signed-table prime-depth migration](https://github.com/eliottcassidy2000/math/commit/b5d5f65d564df51f95324674ae261d5570e7cf79): increasing local precision can leave an exact tie before revealing a new digit.
- [Valuation-word poset](https://github.com/eliottcassidy2000/math/commit/7d59c60648c541cb4ca2d86635f25a916eb1844c): a named adjacent swap has an explicit affine charge, which telescopes here into a difference of powers.
- [Modular handoff resolvent](https://github.com/eliottcassidy2000/math/commit/428811f9c1596f9b79f7c80b83c9ddaa5c9b90a3): quotient by a clock that acts on actual affine packets, not by an arbitrary identification of equal digits.

I checked the offset identity by integer enumeration for r=2,...,20. This is a packet decoding theorem, not a descent or prime-factor search.

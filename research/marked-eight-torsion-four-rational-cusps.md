# Four rational cusps pay a quarter of the one-cusp height coefficient

Follow-up to the [two-cusp marked torsion height theorem](https://github.com/eliottcassidy2000/math/blob/1edc04e4ac608be485fa492ce1ebd534a46dcccb/research/marked-eight-torsion-balanced-cusp-height.md). The four rational width-eight cusps in that very same chart give a sharp uniform coefficient for the combined marked index when the bad-prime set may vary.

Let t=a/b be in lowest terms, E_t as in the first note, and let M_8 be the product of the local marked indices p^{m_p} over the odd primes at which t reduces to 0, ∞, +1 or −1. Here m_p is the positive order of contact with that cusp. The four contacts are the valuations of a, b, a−b, a+b. No odd prime divides two of the four forms, by gcd(a,b)=1 and the fact that a shared divisor of a±b divides both 2a and 2b. At 0 and ∞ use the equation already given. At ±1, u has a pole of order m_p. The change x=u⁴X, y=u⁶Y gives Y²=X(X+u⁻⁴)(X+1). This chart is minimal with split nodal reduction and discriminant exponent 8m_p. Crucially 4P=(0,0) still hits the node, so the very same marked P has component image of order eight and index m_p at all four cusps.

Consequently M_8 is exactly the odd part of |ab(a−b)(a+b)|. For H=max(|a|,|b|), this product is at most H⁴: |a²−b²|≤H² and |ab|≤H². Hence

    h(j(E_t)) ≥ 12 log M_8 − O(1).

The coefficient cannot be increased. Take a=4n+1, b=8n+6 with n positive. Their gcd divides b−2a=4 and a is odd, so they are coprime. Three of the forms are odd, the other has 2-adic order exactly one, and all four have size comparable to n. Thus log M_8=4 log n+O(1) and h(j)=48 log n+O(1). The parameters converge to the interior real point 1/2, so compact complex moduli do not undermine the example. Restrict n≡0 mod 11 and n≡11 mod 13. Then t≡2 at both primes, fixing the good-prime reductions and proving rational torsion exactly C2×C8 as in the first note.

For prescribed primes and prescribed assignment to the four cusps, the gluing problem before exact valuations and coprimality is a rank-two lattice: impose a≡0, b≡0, a−b≡0, or a+b≡0 modulo the indicated prime power. The simultaneous map from Z² onto the product of cyclic target rings is onto by CRT, so the lattice has index M. Primitivity and avoidance of one extra level at each prime are additional constraints; unqualified use of a shortest vector is not a proof of the arbitrary-prescription upper bound. In contrast to the two-cusp minimax factorization, the natural joint observable is a product of four distinct linear forms on the same primitive pair. The forms are two opposite pairs related by (a,b)↦(a+b,a−b); this swaps the pairs up to factors of two, so it is genuinely an involution on the odd local cusp ledger after projectivizing.

Scope: the lower bound is for four rational width-eight cusps in this explicit family, the sharpness family allows S to vary, and the claim is neither a height inequality for all elliptic curves nor an absolute shtuka.

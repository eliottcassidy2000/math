# When every modular signed Collatz conjugacy is odd

Use the branch-labeled maps H(x)=x/2 and O±(x)=(3x±1)/2 modulo odd M; this does not impose the integer parity guard. Start from [Lagrange's reduced-cycle and three-point monodromy classification](https://github.com/eliottcassidy2000/math/blob/bd3918dd56dd229d9dafeb992450dcf125da8569/research/signed_collatz_mixed_odd_tables_fiber_monodromy_20261214.md). A signed conjugacy is negation composed with a centralizer C of (H,O+). It is odd exactly when C commutes with negation.

**Criterion.** If 9 does not divide M, negation is already unique. If M=3^a b, a≥2 and 3∤b, **every** signed conjugacy is odd if and only if
`v₂(ord_p(2)) = 1 for every prime p dividing b.`
The condition is vacuous at b=1. Thus M=99 has only odd conjugacies despite having more than one; M=45 and M=63 admit genuinely nonodd ones for different reasons.

## Pairing or closing the reduced cycles

Negation permutes the reduced H-cycles. On a pair of distinct cycles it carries one fiber's choice to a prescribed choice on the other if C is odd. Consequently a pair of distinct eligible cycles always produces a nonodd example: change one fiber and leave its opposite unchanged. On a single self-negative reduced cycle of length l with nonzero reduced point, the action of negation on the cycle is H^(l/2). The condition on its three-point fiber is commutation with both the monodromy μ and
`D = H^(−l/2) ∘ (−1).`
This D commutes with μ and squares to μ⁻¹. In the zero reduced cycle, negation just swaps the two nonzero lifts, and C fixes zero and commutes with that swap automatically.

If the reduced 3-component is nonzero and divisible by 3, being self-negative forces l/2 odd: after stripping its power of 3, H^(l/2) must negate a unit modulo 3. Thus D on the three-point fiber has slope −2^(l/2)=1 mod 3; it is a translation, and no extra restriction is imposed. Indeed μ is either a 3-cycle (whose centralizer is the translations) or the identity (then D²=1 forces the translation D to be trivial).

If the reduced 3-component is zero and the b-component is nonzero, a self-negative cycle has l even, so μ=id. Its three lifts have 3-components 0 and ±3^(a−1). The map D is trivial for l=2 mod 4, and is a transposition for 4|l. Hence the self-negative factor S₃ stays S₃ in the former case and shrinks to C₂ for odd conjugacies in the latter. This also gives the full odd subgroup: pair opposite reduced cycles and impose a single common transported choice per pair; for fixed cycles apply the reductions just described.

## Arithmetic reduction of the criterion

In the zero 3-component layer choose a b-coordinate of additive order p for each prime p|b. If ord_p(2) is odd, its reduced orbit and the negative orbit are distinct. If 4 divides ord_p(2), the orbit is self-negative but D is a transposition, permitting a nonodd choice in the larger S₃. These prove necessity.

Conversely if all the prime orders have 2-adic valuation one, so do their orders at any positive powers (the order can only grow by a power of an odd prime). For every d>1 dividing b the length l_d=ord_d(2) is then 2 mod 4, and its half-power is −1 on each prime power: the local midpoint is the unique element of order two, and the ratio of the two half-orders is odd. Thus every b-cycle is self-negative with midpoint odd except the b=0 fixed component. Including a nonzero 3-component simply takes the lcm with an order 2·3^j; all midpoints still agree by the same odd-ratio argument. This rules out the paired and transposition exceptions.

## Coherent towers have no hidden digit

For every fixed odd b coprime to 3, the nontrivial finite choices disappear in compatible towers modulo 3^a b. In fact the reduction of the entire centralizer at level a+1 to level a is the identity, by the original requirement that C(x)≡x modulo M/3. Thus a compatible signed conjugacy at all levels is exactly negation.

Even a continuous conjugacy on Z₃ × Z/b that was not assumed congruence-preserving is unique. The same two compositions with translation by 3/8 force C to commute with that translation on the image of O+. Its orbit there is dense: at each finite stage the translated cyclic subgroup is exactly the prescribed mod-three class by CRT. C fixes the image pointwise by continuity, since it fixes O+(0). Now O+ is injective on the inverse limit (multiplication by 3 is injective on the 3-adic factor and invertible on the other), so C must be the identity everywhere. Finite nonodd choices do not give nonodd continuous 3-adic routes.

Archive parallels: [finite phase carries versus fixed group motion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/arc-equivariant-frobenius-carry.md), [Petersen physical versus scalar clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-fifteen-rule90-physical-versus-scalar.md), and [the equivariant bank test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/frobenius-equivariant-bank-permutation-and-subfield-palette.md). The common issue is whether a finite marked permutation descends compatibly, not whether the modular diagram predicts an integer stopping time.

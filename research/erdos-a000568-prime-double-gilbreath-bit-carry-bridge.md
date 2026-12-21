# A000568 reads Gilbreath's parity exactly, but needs a signed carry for the next bit

Use the [prime-double Burnside law](https://github.com/eliottcassidy2000/math/blob/d68166bdd0642da9fb4f40ac54e4552c8629ecef/research/erdos-a000568-four-bit-prime-doubles-coxeter-overlap.md), the [binary Gilbreath lane](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-gilbreath-depth122-binary-lane-exact-xor-and-gated-odd-lane.md), and the [tournament memory bridge](https://github.com/eliottcassidy2000/abstract-structures/blob/e5673f709479b56cb35a0af5b916cd8a3f5aaafa/concepts/marked-path-jet-comparison/tournament-prime-double-parity-and-gilbreath-guard.md). This is a correspondence on **prime-indexed even tournament sizes 2p**, distinct from [Lagrange's contiguous even-order bit tape](https://github.com/eliottcassidy2000/math/blob/f264f9ca8da69caeb581e8e92c344f2b0963086f/research/lagrange-a000568-low-bit-gilbreath-newton-charge-and-mrb.md).

## The tournament code is linear for three bits, quadratic at four

Let x=(p−1)/2 and U=A000568(2p)/2^p for p≥7. Modulo 16 the prime-double law is U=3x for x even, U=14−x for x odd. Write x_j,U_j for the bits from the right, with j=0 for the units bit. The algebraic normal form is
```
U_0=x_0,   U_1=x_1,
U_2=x_2 ⊕ x_0 ⊕ x_1,
U_3=x_3 ⊕ x_0 ⊕ x_2 ⊕ x_2(x_0 ⊕ x_1).
```
These identities can be checked on the sixteen x residues, or by expanding the two cases above. Thus the first three bits commute with any bitwise Pascal fold after the fixed linear change of basis, but folding the fourth bit needs the one named product plane. At a dyadic depth e=2^j the polynomial correction itself has a three-term update: for bit tapes a,b,
`Δ^e(ab)_i=a_i Δ^e b_i ⊕ b_i Δ^e a_i ⊕ (Δ^e a_i)(Δ^e b_i)`.
Here Δ is neighboring XOR, so Δ^e is XOR with the translate by e. This is a finite observation dictionary, not an identification of tournament counts with prime gaps.

## The actual integer triangle

For consecutive primes p_i starting at p_i≥7, set x_i=(p_i−1)/2 and g_i=x_(i+1)−x_i. Let D be absolute adjacent difference and let C_i=U_0(p_i). Since |a−b|=a+b mod 2, the units bit at depth r on the actual half-gap triangle is
`bit_0(D^r g)_i=Δ^(r+1) C_i`.
In particular at depth 2^j−1 only the two tournament readings at the ends matter.

The initial second bit of g_i is the XOR of the two x_1 bits plus the usual borrow `(1−x_0(p_(i+1))) x_0(p_i)`. All of this is in U_0,U_1. For subsequent absolute folds, put b(a)=bit_0(a), c(a)=bit_1(a). Direct subtraction of the smaller from the larger gives the exact second-bit rule
`c(|a−b|)=c(a)⊕c(b)⊕1{opposite parities and the larger value is even}`.
If the parities agree the borrow vanishes; if they differ the even larger operand has to borrow from its second digit. Thus the second-bit row is driven by a Pascal XOR with a single comparison guard per opposite-parity pair. In particular, if G_s denotes this marked guard tape at row s, then
`c(D^r g)=Δ^r c(g) ⊕ Σ_(s<r) Δ^(r−1−s) G_s`,
where the sum is over F₂. All missing information is explicit at this precision.

## A hostile control on consecutive primes

The triples (6907,6911,6917) and (14107,14143,14149) both have residues (27,31,5) modulo 32. Thus their four normalized tournament digits are identically (1,15,6) as residues modulo 16. Their half-gaps are respectively (2,3) and (18,3). The first difference is 1 in the first triple and 15 in the second, so the height and its second bit disagree. Even the *cold versus hot* decision differs at this cell. Exactly one guard flips: in the first case the larger value is odd, in the second it is even. The triples are verifiable by trial division of every integer in the two short ranges.

The result gives a genuine transfer of the arbitrary-depth parity row from tournament bits, and a precise obstruction to transferring the integer height from those same four bits. The counterexample is not at the prime-2 leading wall, and no leading-wall theorem is inferred.

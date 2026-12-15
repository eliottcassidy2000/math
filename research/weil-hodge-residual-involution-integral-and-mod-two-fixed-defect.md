# The residual involution: integral norms and two extra dyadic fixed classes

Use [Cauchy's invariant lattice and free-cover descent](https://github.com/eliottcassidy2000/math/blob/d1ff9692381ea4256907ec267302640cf5456ffc/research/hodge-eight-plane-residual-full-invariant-lattice.md) for a general smooth residual (2,2,4) surface S of the eight-plane net. Put L=H²(S,Z), I=L^τ, J=L^(−τ). Here L is even unimodular: S is simply connected and K_S=2H. We distinguish the eigensublattices, the norm images, and fixed classes **after** reduction.

## Anti-invariant intersection form

The total signature is (39,135); I has signature (19,67), so J has signature (20,68). I is the scaling by two of the even unimodular lattice U^19⊕E₈(−1)^6. Thus I's discriminant group is (Z/2)^86 and its discriminant quadratic form takes integer values modulo 2Z. The orthogonal complement in L has the opposite discriminant form by primitive unimodular gluing. It follows that
```
J ≅ U ⊕ U(2)^19 ⊕ E₈(−2)^6.
```
Indeed this model has the given signature and the same 2-elementary invariants (length 86 and parity invariant zero). Apply [Nikulin, Theorem 3.6.2 and its indefinite uniqueness statement](https://www.mathnet.ru/links/191fb6f15a99cc4197e0843dd35010cf/im1677_eng.pdf#page=42). The direct sum is an abstract isometry, not a canonical splitting or a statement about which vectors are algebraic.

## Norm images and finite reductions

Orthogonal projection of L onto I⊗Q has image I^∨, and analogously for J, by primitivity and unimodularity. Therefore
```
(1+τ)L = 2 I^∨ = I,
(1−τ)L = 2 J^∨,      J/(1−τ)L ≅ (Z/2)^2.
```
The last index is 4: J has rank 88 and discriminant length 86, and 2J⊆2J^∨. Thus the norm onto genuine integral fixed classes is surjective, but the signed difference misses two anti-invariant bits.

One can read this even without using the intersection-form classification of J. Choose a basis e_i of I. The map L/(I⊕J)→I/2I induced by 1+τ is an isomorphism. Likewise 1−τ identifies L/(I⊕J) with 2J^∨/2J. Choose a basis y_1,…,y_88 of J with the reductions of the first 86 spanning that latter image; the basis exists by lifting an invertible matrix over F₂. Match their reductions to those of (1−τ)x_i by choosing the e_i basis accordingly, where x_i is a preimage under the norm. Modify each x_i by an element of J to make (1−τ)x_i=y_i for i≤86. Then x_i and τx_i generate e_i and y_i and represent the full gluing quotient. Together with y_87,y_88 they form a Z-basis of L. In this basis τ exchanges 86 pairs and negates the last two coordinates. This is a module decomposition, not an orthogonal one.

In particular for every m≥1,
```
(L/2^mL)^τ  ≅ (Z/2^m)^86 ⊕ (Z/2)^2 .
```
The last summand is **not** in the image of integral invariants: on each sign coordinate it is the class of 2^(m−1)y. The norm on the reduction has exactly the first summand as image, irrespective of m. At an odd modulus no extra fixed directions occur. At modulus 2 the nilpotent 1−τ has image dimension 86 and kernel dimension 88. It is emphatically not an exact square-zero return (image equals kernel would miss the two sign bits).

Archive crosswalk: [square-zero return and fixed-address defect](https://github.com/eliottcassidy2000/abstract-structures/blob/f52eb34e9fb988cdcefbd839134ea935a9e5a5a2/abstract-concepts/square-zero-return-and-fixed-address-defect.md) separates fixed marks from the norm; [marked Ferrers read guards](https://github.com/eliottcassidy2000/absolute-shtuka/blob/cbc4d08a7bdc689a39bd4850670d7315870ca4be/sources/weil-ferrers-heterogeneous-read-guard-dual-columns.md) distinguish named reduction costs; [the boundary half-sums](https://github.com/eliottcassidy2000/math/blob/ad150a202c6bb5be38f0cb85f146a7a3f5e8aaa3/research/hodge-eight-plane-boundary-quartic-fiber-lattice.md) concern a much smaller generated lattice. The two top bits do not supply the missing residue correspondence, and the toy comparison with Witt marks does not identify a source chart.

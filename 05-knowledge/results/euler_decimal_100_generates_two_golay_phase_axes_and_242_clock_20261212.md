# The +100 multiplier separates the two binary Golay phase axes

This extends the [89 and +100 local clock comparison](https://github.com/eliottcassidy2000/math/commit/7db5e6b8c68097e8290fa0c2b9f59f2353043403) and the [89-cell multiplicative-center calculation](https://github.com/eliottcassidy2000/math/commit/11744507d7024ef8ab8db401c9858fc00a09264f). Work on exponent addresses Z/(2^11−1)=Z/23 × Z/89. These are exponent coordinates in the binary syndrome field's nonzero multiplicative group, not the additive syndrome vector space.

At 23, 100=2³. At 89, 100=11=−2⁸. On the two order-11 phase axes, squaring the decimal multiplier gives exponents (6,16)=(6,5) mod11, whereas Frobenius doubling has (1,1). Their determinant is −1 mod11, so the two operators generate both order-11 phases independently. Moreover 100^11≡622 mod2047 is (1,−1) under CRT. Thus
```
<2,100> ≅ C11 × C22, order 242,
100^11: 23 fixed addresses and 1,012 exchanged pairs.
```
The action of this group on exponent addresses has 15 orbits: 1 of size 1, 2 of size 11, 4 of size 22, and 8 of size 242. This follows by multiplying the three orbits of the order-11 action on F_23 (one zero and two nonzero rails) with the five orbits of the order-22 action on F_89. In particular the 3×5=15 here is a product of two phase-orbit sets, not Petersen incidence.

The number 242 is also the number of nonzero syndromes of the perfect ternary Golay decoder, and its field-model multiplicative group would be C242. An eight-way choice of one binary 242-element orbit matches that cardinality exactly, but **the regular actions are inequivalent**: C242 has an element of order121 and <2,100> has exponent22. This gives a precise second-digit distinction rather than a count comparison. Likewise the 1,012 exchanged pairs above match one reported winding-sector count in the Golay torus, but no bijection between those two constructions is asserted by that equality.

On the actual binary syndrome field, x↦x^100 is a multiplicative bijection but not additive: if it were additive too, it would be a field automorphism, hence x↦x^(2^j) for some j. Those maps have order dividing eleven and coherent phases on both CRT sides, whereas this one has order 22 and splits the phases. This is the exact cost of using the decimal step as an adaptive second phase control.

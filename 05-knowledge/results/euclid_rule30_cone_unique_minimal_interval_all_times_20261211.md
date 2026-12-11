# The right-aligned minimal-width cone window is unique at every time

A continuation of [the one-step growing cone erasure theorem](https://github.com/eliottcassidy2000/math/commit/0fd7aa6dc83bbbb4fdec74a0da94a04048de5dc5). Start from arbitrary width w≥3 binary inputs, extended by zeros. At every time t≥1, among contiguous windows of width w in the width-(w+2t) cone, the **right-aligned** window is the only injective read of the original input. In fact any read of the final row that omits the rightmost coordinate loses information, even if it keeps all other coordinates.

Work in the frame moving with the right rim, with bit 0 the outermost and bit j counting inward. The exact update on an untruncated nonnegative integer is
```
R(X)=X XOR ((X<<1) OR (X<<2)).
```
Modulo 2^w this is a triangular bijection: output bit j is input bit j XOR a function of preceding lower bits. Thus the right-aligned width-w read after any number of ticks is injective.

**Persistent two-state collision.** If two rows have identical bits at all positions j≥3 and their bottom three bits are the unordered pair {5,6}, then after R they again agree at every j≥3 and their bottom bits are {2,3}. Conversely {2,3} with identical higher bits maps to {5,6} with identical higher bits. To check the first direction, 5 and 6 have the same bit 2 equal to one and complementary bottom two bits. Bit 3's OR is therefore forced to one, bit 4 sees only equal inputs, and all later bits agree. The bottom triples update explicitly to 3 and 2. In the reverse direction only bit 0 originally differs, and no OR at bit 3 or higher reads it; the bottom triples update to 6 and 5. The pair {2,3} differs only at bit 0, whereas {5,6} differs at bits 0 and 1.

For even t choose initial low triples {2,3}; for odd t choose {5,6}, with arbitrary identical higher bits through position w−1. Their outputs at time t differ in exactly the rightmost coordinate. Every other contiguous width-w window omits that coordinate, so it cannot decode the input. No periodicity of the entire cone is asserted: only the difference support and the bottom triples alternate exactly. This is a boundary-read obstruction for arbitrary rows, separate from the single-seed center behavior.

## Noncontiguous reads: a compulsory rim and a replaceable top input bit

Since R(2^j X)=2^j R(X), translate the two-state collision inward. For every t, all coordinates with rim indices j=0,…,w−3 are indispensable, even among arbitrary noncontiguous reads. At even t the pair {2,3} itself has only two bits, so the translation by w−2 is also legal and coordinate w−2 is indispensable.

Coordinate w−1 on the other hand is individually erasable for all t≥1. Keep the rightmost w−1 bits (indices 0,…,w−2), and the outermost left bit (index w−1+2t). The former invert to the bottom w−1 seed bits by triangularity. The latter equals the top seed bit: each tick advances the highest occupied index by two, so a seed supported below w−1 can never reach that coordinate, and one with the top bit set always does. This gives an alternative marked width-w information set and shows that uniqueness above genuinely concerns contiguous windows.

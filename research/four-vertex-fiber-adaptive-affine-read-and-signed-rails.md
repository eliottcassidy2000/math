# The four-node metagraph is the parity shadow of a quadratic Gauss read

Work in the fixed path 0→1→2→3. Let a,b,c respectively reverse the three free arcs 02,03,13 from the transitive presentation. Direct enumeration of the four triples gives the **integer** triangle count
```
C=a(1−b)+c(1−b)+b(1−a)+b(1−c)
 =a+c+2b−2b(a+c).
```
Its parity is a XOR c and its carry is ac + b(1+a+c) over F₂. Thus the classical four-vertex XOR cue is exact, but the full cube has an extra seam b. If a≠c the count is one regardless of b; if a=c the carry is a XOR b. Scores distinguish the remaining odd pair: (a,c)=(1,0) gives the triangle with a sink, and (0,1) the triangle with a source. This yields the size-four class fibers 1,1,1,5: one transitive, one source, one sink, five strong.

The entire class type is given by a sharp *two-step adaptive affine read* on the three free bits:
1. Read a XOR c.
2. If it is 1, read a to distinguish source and sink. If it is 0, read a XOR b to distinguish transitive and strong.
Two reads are necessary because there are four classes. In contrast a fixed affine bank needs all three bits, even with arbitrary decoding, since the unique transitive presentation forces the kernel to be zero. This is the same physical 00/11 seam at which the paired [eight-phase gluing reads](https://github.com/eliottcassidy2000/math/blob/aaaed0248900fb6b5e3ca2ea7432662646d3c1f4/research/eight-phase-free-gluing-one-bit-after-cancellation.md) keep the carry. The two singletons on the odd branch are converse, not two differently weighted copies of one presentation.

## The full phase table at four labels can be read with two literal quartet comparators

For four independent odd labels write p_i=1+2x_i+4y_i and pair x_1,x_2 and x_3,x_4. Use a four-vertex chart with b=0 for each pair. Its integer triangle count is exactly the pair weight, so its parity is the disagreement and its carry records 11. Adding the two weights, the full low-part carry is
```
x1*x2 XOR x3*x4 XOR (x1 XOR x2)*(x3 XOR x4).
```
The third term is the cross-pair carry; treating the two pair reports as just two independent XORs discards it. A sole parity on the y_i must still be taken. When the overall phase has canceled, that last parity is literally the only additional bit needed for the free cut; the count of allowable binary shadows is a different observable and is not the 1,1,1,5 census.

## Keep the two scale axes and the CRT mark separate

An address h on the signed two-halving rail moves by 3/4 while its divisibility coordinates change by (v2,v3)→(v2−2,v3+1). After two such moves h scales by 9/16, not 9/4. The ratio 9/4 is exactly the product in the two-dimensional *tensor* move where two numerator axes triple but the denominator 4 is shared only once. One can define this independent operation on a mixed marked matrix entry (x,y)↦(3x/2,3y/2), so its product xy scales by 9/4 and successive steps require one dyadic digit per axis. This product rule does not change the actual 3/4 rail or the geometric [rank 9 versus rank 4 observer](https://github.com/eliottcassidy2000/math/blob/250105616eb774bcfb25c0097d655303785cad3e/05-knowledge/results/wedge_aliquot_quarter_clock_rh_bit_20261209/THIRTY_NINE_AND_PSEUDODOUBLING.md).

For the [twin-sandwich tetrahedron](https://github.com/eliottcassidy2000/math/blob/bf067822df42e90063c3f32f06a6a412b9716527/05-knowledge/results/twin_sandwich_2468_tetrahedral_gate_20261209.md), the exact CRT contrast is to separate local choice from common choice. For an odd squarefree modulus with primes in classes 1,3,7 mod 8 and no class 5, using named local signs yields 2^s allowed sign assignments, where s counts the class-1 primes. A global sign exists iff one of classes 3 and 7 is absent; there are two global signs exactly when both are absent. Thus 21 has one local assignment (opposite signs) and no common one. The live twin-prime rail h≡0 mod3 deletes both forbidden flank contacts at 3; it is not additional depth along the dyadic face {2,4,8}. Neither arithmetic chart changes the independent global cutoff for actual twin primes or actual Fermat orientations.

# Arbitrarily many low bits miss a seven-gap first entry

The [actual mod-four prime alias](https://github.com/eliottcassidy2000/math/blob/dd41a5aabae1441743462a79b5395d58d1b64b21/research/gilbreath-width-seven-mod4-sign-complete-first-entry-alias.md) extends to every finite number of low bits, with conditional consecutive-prime witnesses. No prime tuple conjecture is needed for the explicit cone construction or its admissibility.

Start with half-gap words A=(12,3,22,2,3,4,6) and B=(12,7,18,2,3,4,6). Put V=9B−A=(96,60,140,16,24,32,48). For any integer k≥1, define
```
B_k = B + 105k V,
A_k = B_k + k(A−B).
```
The width-seven cones for A_k and B_k have the same complete adjacent direction log (including ties), the same first and last gaps, and the same span. Every cell agrees modulo 4k. But B_k first enters the ≤2 band on the left edge at depth 3 (height 1), while A_k never enters the band. This does not describe the distinguished global wall starting from prime 2.

## Verify the common chamber and the first entry

For each row, the displayed sign pattern is that of B. Apply the linear differences using those signs to V and to A−B. The rows of signed *parent differences* before multiplying by that row's signs are:
```
depth    B                       V                         A−B
0        -5  11 -16 1 1 2       -36 80 -124 8 8 16       -4 8 -4 0 0 0
1         6   5 -15 0 1          44 44 -116 0 8          4 -4 -4 0 0
2        -1  10 -15 1             0 72 -116 8           -8 8 -4 0
3         9   5 -14              72 44 -108              0 -4 -4
4        -4   9                 -28 64                  -4 8
5         5                      36                       4
```
In each nonzero V column its multiple 105 dominates any opposing A−B contribution; where V vanishes either both are ties or A−B agrees in sign with B. Thus both families remain in the same chamber for all k, and the height array is linear there. The left edges are the corresponding linear combinations of
```
B:    12  5  6  1  9  4  5
V:    96 36 44  0 72 28 36
A−B:   0  4  4  8  0  4  4.
```
Only the fourth coordinate of B_k lies at most 2. Since the difference words are multiples of 4k, every derived cell is also congruent modulo 4k. For arbitrarily many dyadic bits choose k divisible by the corresponding power of two.

## Conditional prime transport

Take k≡1 mod 105, as well as any desired divisibility k≡0 mod 2^j, by CRT. The physical offset patterns of A_k and B_k (twice cumulative half-gaps) reduce to the original A and B offset patterns modulo 3,5,7, respectively; the mod-2 condition is automatic. The original consecutive prime examples show admissibility at those primes, since the primes in the blocks are larger than 7. Every other prime is >8, so eight offsets cannot fill its residue classes. Therefore both growing templates are admissible. For each template separately, assign every skipped odd offset its own guard prime larger than the span and use CRT to make that site composite. At each guard prime no marked site vanishes because its offset differs from the omitted one by less than the guard prime. The resulting marked linear forms are admissible (also impose odd parity). Dickson's conjecture then realizes each template infinitely often as consecutive primes. This is conditional; the original mod-four pair is an unconditional actual-prime example.

The construction adds an explicit direction in the same sign chamber that raises every leading height except the decisive one. It shows that finite low-bit depth cannot rescue this audit in the admissible model, even when all adjacent comparison signs are retained.

# Literal prime-gap repeats: exact cap from circular holes

This refines [Parmenides's literal-word block test](https://github.com/eliottcassidy2000/abstract-structures/blob/2f2af7cb645d9fd4b4efc81b55fcc70a7c9df511/abstract-concepts/mixed-triangle-prism-second-weight-and-prime-gap-blocks.md) by retaining every marked prime inside the repeated block, not only the endpoints. It concerns the integer gap tape, not the Rule 90 parity shadow or Gilbreath's leading wall.

Let w be a nonempty word of positive integer gaps, A its partial sums including 0 and its total S. The offsets of the primes required by h literal repeats are the union of A+jS for 0≤j<h. For a prime p dividing S, the count of surviving start phases modulo p is always p−|A mod p|. For p not dividing S, place A/S on the circle of p residues (divide by S modulo p), and write g_1,…,g_b for the gaps between successive distinct marks, wrapping cyclically. Then the exact number of surviving starting phases modulo p is
```
                  Σ_i max(g_i−h,0).
```
The proof is that a marked residue covers itself and the next h−1 residues after taking the union of translates. In a circular gap of length g precisely max(g−h,0) residues are still uncovered. The uncovered residue determines the negative scaled start. Thus p forbids h repeats if and only if max g_i≤h, without an assumption that p is the first prime not dividing S. Above p this is an unconditional obstruction to actual prime occurrences.

For a finite wheel of distinct primes the phase counts multiply by CRT. For plain prime-tuple admissibility the calculation is exact: if every p dividing S leaves a phase, the maximum h is min_{p not dividing S}(max g_i−1). This calculation terminates: any p not dividing S gives an initial finite upper bound H, and a set of h|w|+1 offsets cannot cover a prime larger than h|w|+1. This exact modular cap does not guarantee a prime occurrence.

**A sharp, rotation-sensitive example.** For w=(2,10,2,10,6), S=30 and A={0,2,12,14,24,30}. The marks scaled by S^{-1} at p=13 are {0,1,3,6,7,10}, with maximum circular gap 3. At each of p=7 and p=11 the largest gap is 4, so both survive three repeats separately. The primes dividing 30 do not obstruct. Rotating w to (10,2,10,6,2) moves the first obstruction to 7 and 11: both have maximum gap 3, while 13 now has gap 4. The same multiset, total span, and repeat cap do not specify the detecting prime.

Two repeats of the first phase actually occur at consecutive primes
```
4229, 4231, 4241, 4243, 4253, 4259, 4261, 4271, 4273, 4283, 4289.
```
Trial division of every number in [4229,4289] gives exactly that list. It is a marked 10-gap subword of the earlier cap-seven witness, not a new length record. The exact above-13 cap for this literal motif is therefore attained. Every three aligned blocks above 13 must contain a mismatch, strengthening the one-in-six bound from inspecting only endpoints modulo the first nondividing prime 7. A binary XOR shadow by itself does not imply that the integer word repeats.

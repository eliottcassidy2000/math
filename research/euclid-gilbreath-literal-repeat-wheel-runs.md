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

## A cross-block obstruction: 3 in 5, rather than 2 in 3

Now retain the gap alphabet G={2,6,10,14} of the earlier cap-seven study, and compare disjoint five-gap blocks to w=(2,10,2,10,6), above 13. Mark a matching block by 1. In addition to 111, the pattern 11011 is impossible. In a five-block window with four matches, 11011 is the only possible pattern avoiding 111. Hence at most three of every five blocks match; at least 2 floor(B/5) of B disjoint blocks mismatch. This statement uses the full alphabet restriction.

For the obstruction, keep the **same integer span** of the middle block across three separate prime tests. Let x be the start of the first double match; its allowable start set A_p is computed from the previously listed eleven marks. After x+60, enumerate five gaps from G, refusing any landing on residue zero. Finish at a phase in A_p so the last double match would be possible. Project these middle paths to their spans:
```
 p   A_p       possible middle spans
 5   {2,4}     18,22,30,38,42,50,58
 7   {1,6}     22,26,38,50,54,66
13   {3,4,6}   18,30,34,42,46,54,58,70
```
The first two rows share only 22,38,50 and none survives the third row. The projected constraints already suffice: no joint phase search is needed. For reproduction, start with pairs (x+60 mod p,0) for x∈A_p, iterate (phase,span)→(phase+g mod p,span+g) through five steps g∈G excluding phase zero, then keep rows with final phase in A_p.

The three-match ceiling is sharp on the finite wheel up to 13: start 28253 mod 30030 with the five blocks (14,10,6,14,10), w, w, (6,14,6,10,6), w. All marked points are coprime to 30030. This finite-wheel sharpness is not actual-prime attainment for the five-block statistic.

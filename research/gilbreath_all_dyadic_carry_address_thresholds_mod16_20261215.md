# Every dyadic carry precision has a sharp shared-address threshold

A continuation of the [mod-4 shared bank](https://github.com/eliottcassidy2000/math/blob/3b7971cbbada3e08fd21f9c76689c1bbfb57c70f/research/gilbreath_dyadic_mod4_shared_row_carry_exact_budget_20261215.md) and the [mod-8 one-borrow theorem](https://github.com/eliottcassidy2000/math/blob/374836938ecc537892a7c99af62d17010808ef14/research/gilbreath_dyadic_mod8_shared_row_one_borrow_20261215.md). This counts named physical correction addresses and the formal precision there, not laws for actual consecutive-prime signs. Unlike the [stride result](https://github.com/eliottcassidy2000/math/blob/36475cab44cd11c0de184b8786861f671b634b66/research/weil_gilbreath_mod4_dyadic_stride_and_pair_carry_banks_20261215.md), the apices here form one consecutive strip.

Let N=2^k and let I_B={0,…,B−1}. For a remaining Pascal depth u in [0,N), put
```
S_b(u)={j in [0,u] : v_2(binomial(u,j)) ≤ b},
A_b(k,B)=sum_{0≤u<N} |S_b(u)+I_B|.
```
These are disjoint layer-tagged sites. For modulus 2^(b+2), a correction site reached by a coefficient of valuation v≤b needs b+1−v bits of its correction. If more than one output uses it, retain the highest of these precisions, so the total formal bit budget is A_0+⋯+A_b. The linear top-row term is separate: the signed difference operator D gives the step A_{i+1}=D A_i+2E_i with E_i(j)=max(A_i(j)−A_i(j+1),0), and iterating gives D^N A_0+2 Σ_i D^{N−1−i}E_i. No independence of the actual E_i is assumed.

## Sharp address threshold at every precision

For 0≤b≤k−2, advancing from borrow budget b to b+1 adds **no new sites** iff
```
B ≥ 2^(k−1−b).
```
Indeed put L=2^(k−1−b). Every j≤u divisible by L belongs to S_b(u): subtracting its zero low bits produces no borrow, and in the remaining b+1 bits the last borrow-out is zero since j≤u. Kummer's binary subtraction rule then gives at most b borrows. Both 0 and u are also in S_b(u), so all gaps in the ordered set are at most L. At B≥L every expanded row fills its whole interval [0,u+B−1]. For sharpness take u=2^(k−1). For 0<j<u, the subtraction propagates precisely from the least nonzero bit of j up to the only high bit of u, giving v_2(binomial(u,j))=k−1−v_2(j). Thus on this row the old support is exactly the multiples of L and the next support is the multiples of L/2. For B<L a midpoint interval adds at least one new site before the next old multiple. At b≥k−1 all rows already contain every site independently of B.

More generally for any one row u≥1 with 2^r≤u<2^(r+1), the same argument bounds the largest gap by 2^max(r−b,0), with equality possible at u=2^r. Thus the global threshold follows from one physically named row, not from a count of all apices.

## Exact mod-16 recurrence

Let F_k=A_0(k,B), G_k=A_1(k,B), H_k=A_2(k,B), and define
```
R(m,B)=sum_{0≤a<m} max(0,B+a−m).
F_0=G_0=H_0=B.
F_k=3F_(k−1)−R(2^(k−1),B)  for k≥1.
G_1=F_1; G_k=3G_(k−1)+F_(k−2)−3R(2^(k−2),B)  for k≥2.
H_1=G_1; H_2=G_2.
H_k=3H_(k−1)+G_(k−2)+3F_(k−3)−9R(2^(k−3),B)  for k≥3.
```
Consequently mod 16 uses H_k named addresses and F_k+G_k+H_k correction bits. Here R(m,B) is B(B−1)/2 for B≤m, else mB−m(m+1)/2.

**Proof of the new line.** Write u=M+a with M=2^(k−1)=4ℓ and 0≤a<M. Its support always contains the left block S_2(a) and right block M+S_2(a). A position in the middle has lower index j>a and forces a borrow into the high bit of u. That borrow is cleared there. The table of extra blocks follows by counting the at most two borrows in the lower part, splitting at 2ℓ and then at ℓ:
```
0 ≤ a < ℓ      : ℓ+S_0(a), 2ℓ+S_1(a), 3ℓ+S_0(a)
ℓ ≤ a < 2ℓ     : 2ℓ+S_1(a)
2ℓ ≤ a < 3ℓ    : 3ℓ+S_0(a−2ℓ)
3ℓ ≤ a < 4ℓ    : none
```
To see the middle case split directly, if a<2ℓ and j has its 2ℓ bit set, that bit contributes one borrow no matter the incoming borrow, so the lower index either fits a with at most one borrow or overflows it with exactly one (possible only for a<ℓ). If j lacks that bit it must overflow below it, propagating an additional borrow at 2ℓ; this is the first extra group and again requires a<ℓ. If a≥2ℓ, then j>a has the same 2ℓ bit set and must overflow below it. Its propagation permits exactly one lower borrow, hence the sole extra group when a<3ℓ. An overflow with exactly one borrow in a lower block of length 2ℓ begins at its top bit, giving the ℓ translate of the borrow-free support; this is the elementary one-borrow rule used here.

Without extra groups the baseline contribution is 3H_(k−1)−R(4ℓ,B). On the affected rows (a<3ℓ), restoring the former two-block overlaps adds R(4ℓ,B)−R(ℓ,B). The actual adjacent group overlaps to subtract sum to 4R(ℓ,B), 2R(ℓ,B), and 2R(ℓ,B) in the three affected ranges. These are exact even if expanded groups triple-overlap, because scanning ordered points counts each consecutive gap as min(B,gap). The expanded extra groups sum to 3F_(k−3)+G_(k−2). This proves H_k.

At depth 32:
```
width   mod-4 sites   mod-8 sites   mod-16 sites   mod-16 bits
4  516  594  624  1734
8  716  752  752  2220
16  1008  1008  1008  3024
32  1520  1520  1520  4560
```
In particular at width 8 the fourth modulus bit needs no new place in the tape, even though it still increases the precision demanded at the old places. By contrast at width 4 it adds 30 sites. Neither statement supplies the values at those sites.

## Corpus crosswalk and replay

- [Residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) separates collision counts from ordered bits; [guarded computation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md) keeps the physical cone. The upper-bound proof above uses one uniform sublattice of positions; no model for actual fold choices is imported.
- [March Pascal/Baer study](https://github.com/eliottcassidy2000/math/commit/213abb58b3d710bbc6766e0fc6f3518c33cc74aa) prompted splitting Pascal positions into named binary subblocks. The valuation claim uses literal subtraction, not a trinomial/category equivalence.
- [August Rule 30 lossless Cartier tree](https://github.com/eliottcassidy2000/math/commit/75f308fba25b94c2339eb36f63e33f9f491ee160) warns that deleting a channel invisible at one output can affect later nonlinear behavior. The present calculation instead telescopes signed forcing for a fixed final row and does not transfer Rule 30 coupling.
- [October observable Hankel clock](https://github.com/eliottcassidy2000/math/commit/951dfeafe94865ebd360e40e97136a863d07bc86) separates the observable quotient from an arbitrary observed sample. Here the nested correction address sets give a formal fixed-read quotient, not a statement that hidden sign variations on actual prime inputs realize independent noise.

Replayed 585 depth/width shapes from k=0,…,8, B=1,…,65, computing Pascal rows mod 512 by adjacent sums and counting translated unions by scanning eligible successive positions. Verified 1,820 transition tests across b and 4,374 mod-16 outputs by direct absolute differencing on consecutive prime segments: beginning from the first 700 odd primes, k=2,…,7, start index 0,…,44, width 5+(start mod 27). The separate linear top term and the signed forcing terms were computed with Pascal mod 16; each measured correction was truncated to 3−v_2(coefficient) bits before use.

**Open arithmetic step.** This does not establish a probability law or cancellation in the marked E_i of the actual infinite prime array. The [next-prime collar uniqueness test](https://github.com/eliottcassidy2000/math/blob/0e58acda8eeaf408d38e0a9072b458727010740b/research/gilbreath_ordered_collar_sharp_unique_prime_completion_20261215.md) suggests checking a prescribed physical completion against a short multibit strip, but a local obstruction still needs a bridge to the prime-2 wall.

**Concurrent result.** [The independent all-borrows saturation and marked block decoder](https://github.com/eliottcassidy2000/math/commit/67f0cd6a4458e6e1bed5a1952b52b14e414992e9) proves the threshold for arbitrary depths and develops the local block read. It also independently recovers the width-four example. The additional result of this note is the closed aggregate mod-16 recurrence for every consecutive width at dyadic depth, not priority for the saturation threshold.

# A table-free Roth moment lift and the sharp nine-slip threshold

Follow-ups to [Lagrange's rectangular decoder](https://github.com/eliottcassidy2000/math/blob/0ef7ddb18c0997c2a017d7a0f8c172e1f9b3801f/research/roth-eight-dyadic-slips-exact-parity-moment-decoder.md) and [Euler's closed mixed-branch test](https://github.com/eliottcassidy2000/math/blob/4abbf477aeffec63943adaf1dd99f32b95635f45/research/roth-eight-slip-mixed-moment-three-bit-decoder.md). The finite certificate is unnecessary even to construct the lift. One explicit pair shift, followed by a three-coordinate lift, suffices. A ninth variable removes the mixed-parity obstruction completely.

## Exact image

Let Z,W,U be the first three power sums of N elements of Z₂. For N≥8, a prescribed triple has a mixed-parity realization if and only if
```
Z ≡ W ≡ U (mod 2),   and
K := W − 2(Z−U) (mod 8) is represented by some 1 ≤ k ≤ N−1.
```
For N=8 the extra condition is K≠0, equivalent to Euler's test, and gives 7,168 classes mod 32. For N≥9 only equal parities remain (8,192 classes mod 32). Nine is sharp for unrestricted surjectivity onto the parity-compatible triples: at N≤8 the target (0,4,2) has K=0. An all-even packet gives U=0 mod 4. An all-odd packet would have N divisible by eight, giving W=0 mod 8. Mixed packets cannot have an odd count congruent to zero mod 8. Thus no arrangement works.

## Constructing a seed

Write k for the odd count, a for the number of even entries that are 2 mod 4, and b for the number of odd entries that are 3 mod 4. Then
```
Z ≡ k+2(a+b) (mod 4), W ≡ k+4a (mod 8), U ≡ k+2b (mod 4).
```
These prove necessity and prescribe the parities of a and b: take a ≡ (Z−U)/2 and b ≡ (U−k)/2 mod 2. Fill each group with its prescribed number of residues 2 or 3 and the remainder 0 or 1 respectively. We can choose a seed with at least three residue classes mod 4 and a same-class pair whose shift by +2 on both entries leaves at least three classes. If either parity group has size at least five, choose positive count 1 or 2 of its secondary residue, as required, and use two of the at least three primary residues. Otherwise N≥8 forces 4+4; split both groups using 1 or 2 secondary entries and use a repeated residue in either group. Even if its class disappears after shifting the pair, the other group still uses two classes.

Let ΔZ, ΔW, ΔU be target minus seed. To finish via shifts by 4, the rescaled errors ΔW/8 and ΔU/4 must have equal parity. If not, shift the chosen pair by +2. This preserves the three prescribed low residues. On an even same-class pair it changes W/8 by an odd amount and U/4 by an even amount (the quotients here mean changes). On an odd same-class pair it changes W/8 by an even amount and U/4 by an odd amount. Thus exactly one of the two seeds has the required rescaled parity.

## Three variables, all the remaining bits

Choose x₁,x₂,x₃ in distinct mod-4 classes of the resulting seed. Change each x to x+4h, leaving all other variables fixed. For the rescaled target coordinates
```
(ΔZ/4, ΔW/8, (ΔU/4 − ΔW/8)/2)
```
the polynomial map is the sum over the chosen variables of
```
(h, xh+2h², ((3x²−x)/2)h+(6x−1)h²+8h³).
```
Modulo two, the map as a function on bits has columns (1,x,(3x²−x)/2+1), since h²=h there. The Jacobian has columns (1,x,(3x²−x)/2) modulo two at every h. Both are invertible: the four possible pairs (x mod 2,(3x²−x)/2 mod 2) are the four points of F₂², and any three are affinely independent. Solve once modulo two using the function columns. Then lift from 2^j to 2^(j+1), j≥1, by solving for an increment 2^j times a binary vector using the Jacobian columns. The quadratic error in this increment vanishes modulo 2^(j+1). This proves the whole 2-adic image and constructs ordinary integer witnesses to any finite precision.

For rectangular requests, first complete only the missing low bits of (Z mod 4,W mod 8,U mod 4) to meet the displayed test, then complete the three target coordinates independently to any specified higher bits. If the mixed test fails at N=8, use Lagrange's literal all-even/all-odd descent; that branch was not replaced by a linearization. Checks via residue dynamic programming at N=8,9,10 give 7,168, 8,192 and 8,192 triples respectively, and agree pointwise with the formula. No finite table is used in the proof or witness algorithm.

## Archive routes and limits

- The [Catalan shore quotas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-dyadic-carry-flag-multiple-shore-quotas.md) motivated testing the parity *after* dividing the three rows by their different precisions. This gives the repair bit ΔU/4−ΔW/8, not the parity of a raw moment.
- The [signed Pascal predecessor translation](https://github.com/eliottcassidy2000/translations/blob/main/gilbreath/dyadic-addresses-to-signed-pascal-moments.md) distinguishes the visible bit from what happens at the first reflection. Here the polynomial function over bits and its Jacobian differ; both must be checked.
- The [Erdős #600 matching register](https://github.com/eliottcassidy2000/each-problem/blob/main/erdos-600/perfect-matching-exact-dyadic-depth.md) also separates a paired move and a division by two from the smaller invertible read. This is a shared proof move, not an equivalence of problems.
- [Ramanujan's mixed-precision jet reduction](https://github.com/eliottcassidy2000/math/blob/6bfe83477462fef5c37c3ca45e4e9737983b878c/research/ramanujan_roth_coset_jet_mixed_precision_exact_reduction_20261215.md) removes visible overlapping columns before the final exact-rank test. Here the analogous step is subtracting the rescaled square row from the rescaled cubic row **before** dividing by two. The remaining lift has three named variables, not a pooled total budget.

The nine-variable result is about three local power sums only. It neither grants a ninth shallow displacement to the released Roth recursion nor removes the higher Newton constraints if nine displacements are used. It does not identify a global witness lattice or construct an absolute shtuka.
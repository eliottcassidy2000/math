# One unbased commutator-word count recovers a Heisenberg field partition

The [split and field Heisenberg examples](https://github.com/eliottcassidy2000/math/blob/a633abf3ab85acf1c102bc3ae2f85d45b1142887/research/heisenberg-latin-exterior-homology-towers-still-indistinguishable.md) have identical unmarked dyadic exterior homology towers. The [marked permutation-action theorem](https://github.com/eliottcassidy2000/math/blob/5055512e4dc6c802ff3e3886dc6a00dd026e0800/research/heisenberg-latin-field-partition-first-permutation-gap.md) recovers their field partition from a different read, counting actions on named permutation ports. There is a complementary **single scalar** read with no chosen generators, basis, or center labels, although it still requires the ordered group law.

Let p be odd, let λ=(d_i) partition D≥1, and write G_λ=∏ UT₃(F_(p^d_i)). Choose k≥ceil(D/2). From the number of tuples (x_1,y_1,…,x_k,y_k) in G_λ^(2k) satisfying
```
[x_1,y_1] [x_2,y_2] ⋯ [x_k,y_k] = 1
```
one recovers λ exactly, when p and D are given. The same normalized probability works after adjoining C₂ (its coordinate in every commutator is the identity). This is an unbased count of an ordered relation, not the earlier minimum-size permutation-port problem, and not a reconstruction from additive or exterior data alone.

## Fourier counts and a no-carry read

For a factor with field size q=p^d, project a uniform x,y to their first two Heisenberg coordinates u,v∈F_q². The central commutator is their determinant. For u≠0 the determinant is uniform as v varies, since it is a surjective linear map to F_q. Hence its average under a nontrivial additive character is 1/q², contributed exactly by u=0. A trivial character gives one. Across factors this gives p^(−2j) for a central character whose active fields have total degree j. Thus, by finite character orthogonality, the probability of the displayed relation is
```
π_k = p^(−D) Σ_(j=0)^D N_j p^(−2kj),
Σ_j N_j t^j = ∏_i (1+(p^(d_i)−1)t^(d_i)).
```
Equivalently each individual factor contributes (1+(q−1)q^(−2k))/q. To decode one exact π_k, multiply by p^(D+2kD) and read the result in base p^(2k), reversing the coefficient indices. There is no carry because every N_j is strictly smaller than p^D, which is at most that base (total ΣN_j=p^D, and at least two coefficients are nonzero). The polynomial factors determine λ without needing polynomial irreducibility: find its first positive degree a, divide its coefficient by p^a−1 to get the multiplicity of that smallest field, cancel those factors, and repeat.

Equivalently the sequence of all commutator-word counts encodes the ranks of central alternating forms. For a general class-two exponent-p group that more modest rank-histogram statement follows by the same Fourier argument, where each expectation is p^(−rank), but that histogram need not classify a general group. Here field products make it complete.

## Exact controls and archive transfer

For p=3 and D=2, one commutator (two group inputs) gives fractions 121/729 for the two degree-one fields and 89/729 for the degree-two field. These are 88,209 and 64,881 commuting ordered pairs in the groups of order 729. For p=3 and D=4, the two-commutator decoder gives numerators 43,151,761 and 43,046,801 over the same denominator 3,486,784,401 for partitions (2,2) and (4). These are radix computations, not claims of a minimal word length.

This combines the [commutator-pencil proof](https://github.com/eliottcassidy2000/math/blob/5055512e4dc6c802ff3e3886dc6a00dd026e0800/research/heisenberg-latin-field-partition-first-permutation-gap.md) with [marked Fourier port comparisons](https://github.com/eliottcassidy2000/abstract-structures/blob/30a2fbbb238b54c89405f748f6c0eb985769e3f4/research/grh-prime-power-ray-single-registered-tournament-board.md) and the atlas's [exact-radix observation versus noisy trace distinction](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/exact-vs-noisy-traces). It changes what is read rather than improving precision in the old exterior observation. The Mac Lane operation permits regrouping these *same* transports; it does not replace the commutators by their abelianized shadows, where this read is identically trivial. No claim is made that a given Neményi physical net realizes these finite group transport words.

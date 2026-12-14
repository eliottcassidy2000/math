# Multi-hole prime gluing: exact marked rank, no torsion, sharp amplification

Start from the [actual two-hole prime rectangle](https://github.com/eliottcassidy2000/math/blob/cac29d044a0ed4950e33bd9f4573f4487d8d22cc/research/gilbreath_two_hole_prime_wheel_mixed_apex_20261214.md). Its rank-three prime-local law generalizes to blocks with several movable labels on either side. It is integrally different from the [single-end wheel phase inverse](https://github.com/eliottcassidy2000/math/blob/4baac3201daf503379f2c139decd0102188f0995/research/gilbreath_wheel_provenance_inversion_integral_cokernel_20261214.md), even though both come from missed residue classes.

## The exact bounded-endpoint rank

Let H be the h classes unhit by the fixed middle labels at a prime. At the left end let A⊆H be the classes hit by movable labels; at the right end let B⊆H be those hit there. Coverage of all holes is forbidden, so the compatibility matrix is K(A,B)=1[A∪B≠H]. If h=0 everything is vetoed. If h≥1 and there are at most a,b labels at the two ends, use |A|≤a,|B|≤b and discard A=H or B=H, which have zero rows/columns. Thus replace a,b by min(a,h−1),min(b,h−1).

Allowing all such categories, the rank and the number of unit entries in a Smith diagonal are both
```
1 + Σ_{i=h−a}^b binom(h,i).
```
An empty sum means rank one. This is a statement about the full admissibility alphabet; restrictions on which endpoint categories actually occur only lower the rank.

Proof. Write K=J−F where F=1[A∪B=H]. The A=∅ row and B=∅ column of K consist of ones. Subtract each from the other rows/columns respectively; the resulting integral matrix is diag(1,−F_restricted), with the empty categories removed from F. Reindex rows of F by the missing subset U=H\A. A row with |U|>b is zero; a column with |B|<h−a is zero. The remaining two index families are the same set of subsets S={D⊆H:h−a≤|D|≤b}, with entry 1[U⊆B]. The inclusion matrix Z is triangular with ones on the diagonal in inclusion order. It is unimodular (the full intervals it uses are Boolean), and all remaining directions are pure zeros. This proves the rank and the absence of torsion. Examples: (h,a,b)=(2,1,1) gives rank 3; (3,1,2) gives 4; (4,2,2) gives 7. When a+b<h there is never coupling, since two endpoints cannot fill all the holes.

For several prime places and complete CRT category banks, take the tensor of the local compatibility matrices. The effective ranks multiply, and the integral diagonal still has only units and zeros. This is an integral joint register for the [two-boundary Laurent provenance](https://github.com/eliottcassidy2000/abstract-structures/blob/a804533a5eb201d38734af96170121ff25ddbc7b/cards/marked-ray-escape/gilbreath-two-boundary-laurent-gluing.md): split left and right coefficients into coverage profiles before joining. One cannot infer that all abstract CRT profile combinations are realized in a short actual prime window.

## No denominator, but sharp archimedean error growth

For the full alphabet at one place use U,V≠∅ for the *missed* classes at the left and right boundaries. The matrix becomes G(U,V)=1[U∩V≠∅]. Its inverse is explicitly
```
G^(-1)(U,V) = 1[U∪V=H] (−1)^(|U∩V|+1).
```
To see this use G=Z D Z^T, where Z(U,S)=1[S⊆U], nonempty S, and D(S,S)=(−1)^(|S|+1). Inclusion-exclusion gives the factorization. The inverse uses transpose Möbius matrices; its UV entry is an alternating sum over S containing U∪V. The sum is zero if U∪V≠H and otherwise gives the stated sign. Local error amplification in sup norm is exactly 2^h−1 (the row U=H has that many unit-magnitude entries, and no row has more). A complete multi-prime tensor has sharp amplification ∏(2^(h_p)−1). Sharpness is for arbitrary independently bounded measurement errors: choose their signs to align with the extremal inverse row. In particular k two-hole primes have **no integral denominator but a possible 3^k noise bill**. This is a distinct obstruction from the φ(W) denominator of the phase-index inverse.

For exact marked histogram recovery, a complete bank of these linear reads at each height can be inverted heightwise. If a given row of reads is observed via an independently programmable squared-energy probe, [the squared-energy height inversion](https://github.com/eliottcassidy2000/math/blob/2aaf5998d70ebbdb2e62dcd172d50d1a34373a03/research/gilbreath_fold_squared_pair_energy_exact_sparse_tomography_20261214.md) needs its own signed first moment before this linear inversion. That composability does not assert the physical prime tape supplies independently programmable probes. Conversely, the sharp inverse error gives a concrete same-frame archimedean cost after the integer gluing succeeds.

Three atlas routes: [common-axis reciprocal budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-align-reciprocal-exterior-budgets.md) for separating attainable common errors from incompatible extrema; [Walsh integral normalization](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/frobenius-branch-collapse-and-walsh-bill.md) for checking the whole comparison lattice before splitting; and [odd-prime erasure palettes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/frobenius-odd-prime-erasure-palette.md) for why stable local vocabularies need not supply the complete joint probe bank. This finite admissibility construction neither proves the prime wall nor constitutes an absolute shtuka.

# First finite-size correction to the fixed-quotient recursive fraction

This extends the [fixed-quotient recursive fraction](https://github.com/eliottcassidy2000/math/blob/0e6a6352e4037d8a09b8b1405e3d4615c77ef6d2/research/euclid-gilbreath-exponent-four-rank-recursive-fraction.md#fixed-quotient-of-arbitrary-exponent-its-own-recursive-fraction-is-the-prefactor) and combines it with [Neményi's first shore correction](https://github.com/eliottcassidy2000/math/blob/af128277d72f8df8c82f645e0553dd4e5d115634/research/nemenyi-gilbreath-torsion-shore-first-and-second-corrections.md). All objects are abstract finite abelian two-group extinction listings, not prime-gap arrays.

Let Q=G/G[2] be fixed of order q, N=|G| grow by adjoining elementary factors, R count independent recursive coset trees and T all anchored shortest extinction listings. Define κ=8∏_{j≥1}(1−2^−j)^(2^−j), and λ(Q) as the mean number of order-two steps in an anchored shortest quotient listing. For q≥2,

    R(G)/T(G) =
    [R(Q)/T(Q)] q^(3q/2)/(8^q (2π)^(q/2))
    · N^(−3q/2) (qeκ/N)^N
    · [1 + (3q²/4 − 2qλ(Q))/N + O_Q(N^−2)].

At q=1 the last first-order coefficient is 1/4 instead. Thus the quotient's literal transition statistics distinguish its finite-size correction even when its recursive fraction agrees.

## Proof

Write G=A×C2^b, where A has r cyclic factors of order at least four. For ρ_Q(N)=R(G)/E_log2N, the normalized elementary tree count, the exact hyperplane recurrence is

    ρ_Q(N) =
    [Σ_[Q:H]=2 ρ_H(N/2)^2 + (N/q−2^r)ρ_Q(N/2)^2]/(N−1).

The preceding paper proves ρ_Q(N)~c(Q) N^(−q+1), with c(Q)=8q^(q+1)R(Q)/8^q. We upgrade this to

    ρ_Q(N)=c(Q) N^(−q+1)[1+d_q/N+O_Q(N^−2)].

For q=1 it is identically one, d_1=0. For q=2, c=1 and the first term is exactly one. The leading bound ρ_Q(N/2)=O(N^-1) directly gives ρ_Q(N)=N^-1(1+O(N^-1)). Substituting this improved estimate in the same recurrence gives numerator 1+2/N+O(N^-2), so d_2=3. For q≥4 the same-quotient branch has relative order N^−(q−1), hence cannot affect the first correction. By induction each smaller subgroup H has the same d_(q/2) regardless of its isomorphism type, and squaring its N/2 expansion gives 1+4d_(q/2)/N+O_Q(N^-2). The denominator contributes another 1/N. Therefore d_q=1+4d_(q/2), and for q≥2,

    d_q=(5q²/2−1)/3.

The exact product recurrence for E_d gives

    E_d = κ^N/(8N²) [1+1/(3N)+O(N^-2)].

Indeed the finite product differs from the limiting product by the factor exp(−N Σ_{j>d}2^-j log(1−2^-j)). Its logarithm is N Σ_{j>d}4^-j+O(N Σ_{j>d}8^-j)=1/(3N)+O(N^-2).

Neményi's count is T(G)=T(Q)(h!)^q/h [1+2λ(Q)/(h−1)+O_Q(h^-2)], h=N/q. The factorial Stirling factor is 1+q²/(12N)+O_Q(N^-2). Dividing the two expansions gives d_q+1/3−q²/12−2qλ(Q)=3q²/4−2qλ(Q) for q≥2, and 1/4 for q=1.

For q=4 the first coefficient is −4 for C4 (λ=2) and −12 for C2² (λ=3): correction distinction even though care is needed with the lead fractions. **Correction to the lead-fraction example:** C2² has six anchored shortest listings and six recursive listings, so both fractions are one. For cyclic quotient q>1, λ=q/2 and the correction is −q²/4; for elementary quotient q≥2 it is 2q−5q²/4. In particular a larger fraction at the limit does not determine the finite-size tilt.

## Three archive mechanisms and the atlas interface

- [S137 weighted determinant stability](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session137_overnight_proof_frontiers_20261102/SYNTHESIS.md#2-quantitative-weighted-stability): keep both sharp coefficient and its correct asymptotic scale; do not conflate equality and near equality.
- [S181 multiport defect transport](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session181_multiport_defect_20261104/synthesis/NOTE.md#4-defect-transport-is-a-joint-observable-not-a-phase): the scalar endpoint does not determine the transport defect. Here equal quotient fractions need not determine the first correction.
- [S252 odd-cycle antipode](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session252_fivefold_bridges_20261111/SYNTHESIS.md#1-the-most-useful-new-theorem-nine-coordinates-become-seven): an exact algebraic cancellation makes a coefficient universal. Here the subgroup-type-dependent weights cancel from the first normalized tree correction, but λ(Q) survives the denominator.

The carrier/mark/move/forgotten-data dictionary follows the [abstract-structures atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md): retain the quotient and the actual adjacent hop law, not only its order. Neither the recurrence nor the asymptotic says that shortest words are realized by consecutive prime gaps.

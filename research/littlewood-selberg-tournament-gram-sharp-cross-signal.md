# Exact cross-tournament signal in the two-register Gram model

The [dyadic Gram interpolation note](https://github.com/eliottcassidy2000/math/blob/3f239bae7e590e2a482fcfb1288690f9e599b548/research/selberg-exact-dyadic-prime-gram-control-tournament.md) uses a conditional reading of Gu's interpolation to prescribe two separately orthonormal lists with a named tournament in their cross-correlations. This note computes the finite sharp signal, independent of whether that arithmetic interpolation is ultimately validated. The construction is about Gram matrices, not the Selberg degree conjecture or automorphic Ramanujan.

Normalize both diagonal Gram blocks to I. A real cross block C is feasible iff ||C||≤1, and strictly feasible iff ||C||<1, by Schur complement (or singular value decomposition). Let S be the ±1 skew matrix of a named tournament, with zero diagonal. If the requirement is (C−Cᵀ)/2=εS, adding a symmetric part to C cannot help: ||(C−Cᵀ)/2||≤||C||. Taking C=εS gives the exact ceiling
```
ε_max = 1/||S|| .
```
Equality is a finite semidefinite boundary, not licensed by an interpolation theorem that requires uniformly positive definite Gram targets. Uniformly subcritical margins are enough for the proposed application.

## The worst tournament of each size, exactly

For real unit vectors x,y,
```
|xᵀSy| ≤ Σ_{i<j}|x_i y_j − x_j y_i|.
```
Simultaneously negate x_i,y_i as needed to place the planar vectors (x_i,y_i) in one half-plane, then put them in angular order. The norms are unchanged and all pair determinants now have the same sign. The sum on the right is the bilinear form of the transitive skew matrix T_m in this reordered chart and is at most ||T_m||. The transitive tournament itself attains the bound.

For completeness, if T_m has +1 above its diagonal, subtract two consecutive coordinates of T_m v=λv. It gives v_{j+1}/v_j=(λ−1)/(λ+1); the first and last coordinates give ((λ−1)/(λ+1))^m=−1. The resulting skew eigenvalues have absolute maximum cot(π/(2m)). Thus **the exact universal contrast ceiling across all named tournaments of size m is tan(π/(2m))**. This improves the 1/(m−1) row-sum ceiling even before adding a safety margin.

## Strongest individual signal and the five-vertex jump

The Frobenius square is m(m−1), and singular values come in equal pairs. At odd m, ||S||²≥m because there are at most m−1 nonzero singular values. Equality forces SSᵀ=mI−uuᵀ with u_i=±1 from the diagonal. Switching the signs of rows and corresponding columns makes u all ones; in that chart equality is exactly the doubly regular tournament equation. Conversely every doubly regular tournament attains it. At even m the bound is ||S||²≥m−1 and equality is precisely the skew conference equation SSᵀ=(m−1)I. This describes equality if such a tournament exists and does not assert existence at all orders.

At m=5 the odd Frobenius bound is not sharp. Write x,y for the two possibly nonzero squared singular values counted once per pair. Then x+y=10, and xy is the sum of the five squared order-four principal Pfaffians. Each of these squares is 1 or 9, so xy∈{5,13,21,29,37,45} and xy≤25. Hence max(x,y)≥7. Two squared Pfaffians of 9 attain exactly 7 (for instance the sign rule with only the (0,2) upper entry positive, all other upper entries negative, using 0-based lexicographic edges).

Exhaustive replay of all 1,024 labelled tournaments yields 384 with zero such Pfaffians and 640 with exactly two. Canonicalizing under vertex permutations gives the stronger-signal class in eight of the twelve isomorphism types. Its exact ceiling is 1/√7, compared with the uniform ceiling tan(π/10) for arbitrary size-five orientations. The calculation uses principal Pfaffians, not converse-class pairing, so it does not equate these eight types with any other collection of eight classes.

## Switching census at five vertices

Normalize the first vertex to beat the other four by diagonal sign conjugation, repeat for every ordering, and minimize the upper-edge binary mask. The 1,024-board replay gives exactly two switching classes, normalized masks 15 and 47. The weaker 384 boards form the transitive switching class (mask 15); the stronger 640 form the other (mask 47). Under ordinary isomorphism, the weaker class has four self-converse types and no converse pair. The stronger one has four self-converse types and both converse pairs. In particular its eight ordinary types are not the eight self-converse types. The converse counts are checked by canonicalizing each tournament and its all-arc reversal separately, without switching.

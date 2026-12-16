# Seven Gewirtz palettes rule out small two-palette spans over characteristic zero

Suppose a double-Gewirtz Moore edge has a **nonconstant fixed-support bank** of k strips in every row. On that bank, write r for the rank over Q (equivalently over R) of the span of all strip indicator vectors appearing in its palettes. Then
`r ≥ 1 + 49(k−1)² / (49(k−1)−360).`
In particular if 10≤k≤15, *no two of the bank's palettes can span all its strips*. More generally r>2k−1 throughout that range, excluding any such small bank in a model whose assigned bank rank is at most 2k−1. This is conditional, and does not say rank 73 necessarily forces that size or rank budget on a permanent bank.

## Bound overlap of two palette projections

View one strip as a length-56 Boolean indicator on the bank support. Strips in one palette are disjoint, so their indicators divided by √56 are orthonormal. Let P_i be the orthogonal projector onto this palette span. For two palettes,
`tr(P_iP_j) = (1/56²) Σ_(p in palette i, q in palette j) |p∩q|².`
A common strip contributes 1 to this trace. For a strip p absent from the other palette, the agreements with its strips q partition the 56 input labels. Their sizes are proper fixed-point counts in the Gewirtz action: 0,1,2,4,6,8,14. By the [exact disjointness test](https://github.com/eliottcassidy2000/math/blob/1ab27ad6257b5d5b0d35e33307d30aca6fc06865/research/moore57-gewirtz-no-eight-nine-palette-rank-at-least-73.md), at most one count can be 14; if one is 14 then none can be 8. Without a 14, the sum of squared counts is at most 8·56=448. With a 14 it is at most 14²+6·42=448 as well. Thus an absent strip contributes at most 448/56²=1/7. The same source proves that two distinct equal-support palettes differ in at least ten strips; remove any common strips before invoking the small-trade veto. Therefore
`tr(P_iP_j) ≤ k−60/7  for i≠j.`

## Use seven classes at once

By the [named agreement-set floor](https://github.com/eliottcassidy2000/math/blob/2e9e086c60c95b6ad5a53c7a12832ac7de73c5b8/research/heraclitus_double_gewirtz_nonconstant_bank_needs_seven_palettes_20261216.md), choose seven different palettes. Their spans all contain one common constant vector on the fixed bank support. Subtract its rank-one orthogonal projector P₀ from each projector and put S=Σ_i(P_i−P₀). Then tr S=7(k−1) and
`tr(S²) ≤ 7(k−1)+42(k−1−60/7) = 49(k−1)−360.`
Because S is PSD, Cauchy–Schwarz on its nonzero eigenvalues gives rank(S)≥(tr S)²/tr(S²). Restoring the shared constant line yields the claimed rank bound. Since a nonconstant bank must have k≥10, the denominator is positive. For k=10,11,12,13,14,15 the exact rounded lower bounds are respectively 50,39,35,32,31,31, all larger than 2k−1. Two palettes share the constant line and so span at most 2k−1.

The bank support must be permanent in this argument, and orthogonal projectors limit this to characteristic zero. The exact fixed-point census is pulled back from the permutation action, not treated as an arbitrary double stochastic matrix. This is a rank test for a specified packet, not an exclusion of the surviving general rank-73 completion.

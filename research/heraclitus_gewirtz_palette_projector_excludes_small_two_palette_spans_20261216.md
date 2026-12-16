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

## Localize the two-repeat count: two changing banks force rank at least 257

The later [two-star repeat cap](https://github.com/eliottcassidy2000/math/blob/5bbfedb030b1dab62814da15a031157afa96b13e/research/moore57-double-gewirtz-stabilizer-orbits-rank-157.md) says that a nonpersistent strip occurs in at most two row stars. The [448 overlap cap](https://github.com/eliottcassidy2000/math/blob/f5733b82e8dc58e47e158663cfa64fa5639d8ed0/research/moore57-double-gewirtz-real-reshuffle-rank-at-least-150.md) was also independently obtained for the global Gram calculation. Applying both separately to a permanent bank gives an additive obstruction distinct from their global rank bound.

Remove the persistent strips from a nonconstant permanent bank, so its remaining size k still has k≥10 and all its strips are nonpersistent. Now use all 56 row palettes, with repeated palettes kept as repeated projectors. Across **ordered distinct rows** the sum of the common-strip counts is at most 56k: a strip occurring once contributes zero, and a strip occurring twice contributes two (one per ordered row pair), at most its incidence count. Thus with the same centered projectors,
`tr(S)=56(k−1),   tr(S²)≤56(k−1)+56·55(k/7−1)+(6/7)·56k=544k−3136.`
It follows that this bank alone has rational rank at least
`R(k)=1+ceil(3136(k−1)²/(544k−3136)).`
This sharpening also permits the test without knowing the number of distinct palettes.

If there are two disjoint nonconstant permanent banks, removing their persistent supports as above gives sizes a,b≥10 with a+b≤55. The span from the two bank supports is a direct sum. On the complement support, any one row supplies 55−a−b further disjoint indicators. Hence the full rational rank is at least
`55−a−b + R(a)+R(b) ≥ 257.`
The last inequality is an exact finite arithmetic test: for 10≤a≤b and a+b≤55, evaluate the displayed ceiling by (numerator+denominator−1) integer-divided by the positive denominator. The minimum occurs at (11,11), (11,12) and (12,12). This does **not** raise the single-bank global floor and does not claim a low-rank edge actually decomposes into banks; it rules out *two* permanent changing banks below rank 257.

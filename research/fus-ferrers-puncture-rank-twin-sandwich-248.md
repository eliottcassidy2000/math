# The punctured divisor staircase on the 2,4,8 twin-sandwich rail

The [Zeckendorf–Ferrers golden-norm box](https://github.com/eliottcassidy2000/math/blob/8038a74e4e85f31fdb57dfd71ae78df2f31290d7/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md) gives literal marked seeds for all-split exponent profiles. The [2,4,6,8 sandwich chart](https://github.com/eliottcassidy2000/math/blob/8038a74e4e85f31fdb57dfd71ae78df2f31290d7/05-knowledge/results/twin_sandwich_2468_tetrahedral_gate_20261209.md) separately marks the two flanks at the live center 6. Here is the exact boundary rule for bringing these two charts together, without mistaking a divisor profile for a primality test.

## Puncturing the staircase can lose zero, one, or two directions

For n≥2 with supplied exponents e_p, and a,b≥1, start with the board `[n | i^a j^b]` on residues 0≤i,j<n. Let R be its unpunctured rank. Delete the single zero residue from each axis, but retain all other residues (including units). Then
`R=∏_p (1+ceil(e_p/max(a,b)))`,
`rank after puncturing = R − [a=1 or n squarefree] − [b=1 or n squarefree].`
All ranks hold over every field, and all nonzero Smith factors equal 1.

Proof: transpose if necessary to assume a≥b. At p^e, a row of valuation i requires column valuation at least `h_i=max(0,ceil((e−ai)/b))`; the distinct thresholds are precisely those for 0≤i≤ceil(e/a), strictly decreasing. After grouping repeated rows and columns, their representatives give the lower-triangular incidence matrix `[j≤i]` in this order. The global matrix is the product-poset zeta matrix, with a unitriangular ordering. The zero row is the maximal index in that poset, and is removed as a *type* only if its entire valuation box collapses to the single original zero residue. This holds iff a=1 or every prime exponent is one. Dually the zero column is the minimal index (the largest valuation requirement), and its type disappears iff b=1 or every exponent is one. If neither type disappears retain the entire zeta minor; if exactly one disappears there is a principal R−1 minor; if both disappear use the principal minor on the proper intermediate indices. In the latter case the remaining minimal row and maximal column are zero, giving the matching upper bound. Each chosen minor has determinant 1, which proves the Smith claim too. Direct binary elimination on valuation boxes matched 490 (profile,a,b) cases.

## The lift through the two live flanks

Set n_e=2^e·5·7 for e=1,2,3: the multipliers 2,4,8 preserve the named twin flanks 5,7 of the live midpoint 6. The full divisor boxes have 8,12,16 addresses. After puncturing, the usual multiplication board has ranks **6,10,14**, by `R−2` at a=b=1. The balanced middle layer is 140, with (F,U,S)=(10,3,7), by the [archived divisor classification](https://github.com/eliottcassidy2000/math/blob/56f8a14a941a45e863d58b1a79ad7a06f50e39b9/05-knowledge/results/trijection_reset_20261020/arithmetic.md). The *powered* boards change their read:

| Depth e on the 2,4,8 rail | (a,b)=(2,2) | (a,b)=(4,4) | (a,b)=(8,8) |
| ---: | ---: | ---: | ---: |
| 1 | 6 | 6 | 6 |
| 2 | 8 | 8 | 8 |
| 3 | 12 | 8 | 8 |

So 4 and 8 lose the distinction between the middle and top tiers, while a 2-power read restores it. This is truncation of local Ferrers height; it differs from a Zeckendorf carry.

For a literal *Zeckendorf seed* model, take instead the split-prime rail `11^e·29·31`. The flanks 29,31 are also twins, about midpoint 30, and 11,29,31 all split in the archived golden norm. The exponent boxes are again 8,12,16, now bijective with the actual golden-norm seed addresses after choosing one prime ideal over each prime. Pull the board back by those marked addresses: exactly the same three ranks survive. One must change the repeated prime when making this literal comparison, because 2 is inert in the golden norm. The template `11^e·29·41` gives exactly the same boards by labeled exponents but the two flanks are no longer twins. Thus the board keeps the local height and can distinguish the balance tier, but it cannot certify the gap-two relation without a named metric flank read. No inference about twin-prime infinitude follows.

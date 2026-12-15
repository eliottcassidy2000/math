# Exact open 255,255-wheel cut tariff and sign rigidity

This takes Euler's [closed tariff](https://github.com/eliottcassidy2000/math/blob/a928bf5cb1827a86526001ed0b4e6be2f8229a22/research/gilbreath-closed-wheel-exact-cut-imbalance-tariff.md) out of the closed setting. Use Kaczynski's [same cut and lift](https://github.com/eliottcassidy2000/math/blob/254f5c2b0968c18fc46ee486171e232400e8c620/research/gilbreath-full-wheel-cut-lap-alternation.md). Put W=255255 and s=244974. Unit lift sites are visited with steps 2t-1, t≥0. The mark w is ±1 and alternates on integer edges except for +,+ across (s+jW,s+1+jW). Neither seam endpoint is a unit, so the only backward step (-1) cannot cross it. Let N count vertices, K count positive marks, B=2K-N, Q sum t over the N−1 gaps, D=2Q-(N−1), and J count forward seam crossings with multiplicity.

## Exact opening price
For even N and even b with 4≤b≤N, the minimum cost of an open unit walk with B=−b is
```
D_min=(b−2)W+3,      Q_min=(N−1+(b−2)W+3)/2.
```

**Lower bound.** Set m_j=(w(z_j)+w(z_(j+1)))/2. This is nonzero precisely when the step crosses an odd number of seams. Therefore |sum m_j|≤J and the precise open-end correction is
```
B = sum_j m_j + (w(z_0)+w(z_(N−1)))/2.
```
In particular J≥b−1. If J≥b, the distance from the first seam to the last yields D≥(b−1)W+1, strictly above the claimed minimum. If J=b−1 both ends must be negative. The closest negative unit before the first seam is s−1 modulo W, and the closest negative unit after the last seam is s+2. Thus D≥(b−2)W+3.

**Attainment.** Start at s−1. Take b−2 leaps of +W, then +3 to the site congruent to s+2. The b visited sites are all negative. If N>b, replace the first +W jump by the three legs +23,+1,+(W−24) through s+22,s+23. The two inserted sites have marks −,+; their ±1 bounce adds any number of further neutral pairs, leaving displacement unchanged. Only unit sites occur. The relevant residues s−1,s+2,s+22,s+23 are directly checked in the replay. Compared with closure the saving is exactly W−1 quotient units.

## The finite cap pins down the extremizer's sign

At N=345744867380 and Q≤259308653508 the exact least K is 172872095063 (b=677254). Its open cost is 259308413321, with 240187 to spare. Decreasing K by just 1 would cost at least 259308668576, overshooting by 15068. Monotonicity of the proved formula excludes all smaller K. The cap gives D≤172872439637<bW, so at most b seams can be crossed. At the exact least K, J is b−1 or b:

- J=b−1: the midpoint sum must be −(b−1) and both endpoint signs must be −.
- J=b: since N−1 is odd and w_end/w_start=(-1)^(N−1+J), the endpoints are opposite. The midpoint sum must be −b.

In either case **every seam is crossed separately, on a step whose two endpoints are both negative**. No cancellation or skipped seam is allowed there. If both ends are negative, all b lap blocks have odd length and net −1. If ends are opposite, all interior blocks have odd length and net −1; exactly one terminal block is even and neutral. The sign constraint is for the exact boundary only. More generally the nonnegative integer J+sum m_j charges a jump of r seams by r−1 when it is −/− with odd r, by r+1 when +/+ with odd r, and by r when r is even. For a near-extremal count this bounds multi-seam jumps and wrong-sign crossings together.

The transfer from the signed 3/4 rail is to keep one sign in all the overlapping charts, not infer the sign from the separate ranks. Here that sign is forced only after retaining the endpoint terms and the exact integral path budget. This does not identify the width-45 coordinate space with a Petersen representation and gives no prime-distribution estimate. The neutral walk still passes the known lower-bound condition on K; even the boundary walk exists on the wheel. The usable next question is whether independent *actual-prime* information forces seam events of the wrong sign or pushes K outside the route's feasible interval.

Archive contrasts: [finite additive representation versus arithmetic uniformity](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/05-knowledge/results/additive_basis_goldbach_zeckendorf_s501.out), [base-nine aliquot affine phase with an integral obstruction](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/05-knowledge/results/aliquot20_base9_tournament_phase_decoder_20261209/README.md), [linked primitive Pythagorean spinor equations with shared prime support](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/05-knowledge/results/abc_pythagorean_fermat_half_cycles_20261127/README.md).

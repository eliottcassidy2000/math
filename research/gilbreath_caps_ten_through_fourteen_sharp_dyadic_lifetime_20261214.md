# Dyadic cyclic lifetimes at caps 10 through 14 are exactly 3P−2

Let L(M,P) be the largest first-zero time under adjacent absolute differences on a cyclic tape of dyadic size P, with integer entries between 0 and M. For every P≥8 and **10≤M≤14**,

    L(M,P)=3P−2.

The same lower-bound tape at cap ten works for all five caps. Its last nonzero row is uniformly 4. This extends the [3P−3 clocks at caps eight and nine](https://github.com/eliottcassidy2000/abstract-structures/blob/d9d2dd8dadab7da097460d228368b23482ef3726/abstract-concepts/gilbreath-sharp-caps-eight-nine-dyadic-lifetime.md), without assuming any cap on the prime-gap array.

The upper bound is already forced by the [even/odd halving bounds](https://github.com/eliottcassidy2000/math/blob/c493203d37ba227d07063d1b20b5c5be06b6e113/research/gilbreath_even_cap_dyadic_lifetime_reduction_20261214.md): for even M=2k use max(L(k),P−1+L(k−1)); for odd M=2k+1 use max(P,P−2+L(k),P−1+L(k−1)). Substituting [L(4)=L(5)=L(6)=2P−1](https://github.com/eliottcassidy2000/math/blob/6987d79d880c08ecc93abf3461bb722e55dad0ce/research/gilbreath_dyadic_caps_four_to_six_sharp_lifetime_and_wedge_20261214.md) proves the desired upper bound already at M=14, hence at every smaller cap. The new step is attaining it at M=10.

## Two eight-phase fronts

For P≥16 start with the zero-padded word

    (10,0,0,0,6,2,0,2,1,0,…,0).

On the infinite zero-padded tape, pass to moving index j=i+t, so the update at j is the absolute difference against j−1. The first nine cells repeat this eight-row block, and all cells after them are binary:

| Phase | First nine moving cells |
|---|---|
| 0 | 10,0,0,0,6,2,0,2,1 |
| 1 | 10,10,0,0,6,4,2,2,1 |
| 2 | 10,0,10,0,6,2,2,0,1 |
| 3 | 10,10,10,10,6,4,0,2,1 |
| 4 | 10,0,0,0,4,2,4,2,1 |
| 5 | 10,10,0,0,4,2,2,2,1 |
| 6 | 10,0,10,0,4,2,0,0,1 |
| 7 | 10,10,10,10,4,2,2,0,1 |

The first nine cells evolve autonomously, and their last cell is always one, so the binary tail is preserved. In ordinary coordinates, the support lies in [−t,8]. Periodic copies evolve separately through t=P−9, when their supports first touch, and the front is then in phase seven. The nonbinary pairs (ordinary position mod P, value) in that row and the following rows are:

| Row | Nonbinary pairs |
|---|---|
| P−9 | (9,10),(10,10),(11,10),(12,10),(13,4),(14,2),(15,2) |
| P−8 | (8,9),(12,6),(13,2),(15,2) |
| P−7 | (7,9),(8,9),(11,6),(12,4),(13,2),(14,2) |
| P−6 | (6,9),(8,9),(10,6),(11,2),(12,2) |
| P−5 | (5,9),(6,9),(7,9),(8,9),(9,6),(10,4),(12,2) |
| P−4 | (4,9),(8,3),(9,2),(10,4),(11,2) |
| P−3 | (3,9),(4,9),(7,3),(9,2),(10,2) |
| P−2 | (2,9),(4,9),(6,3),(7,2) |
| P−1 | (1,9),(2,9),(3,9),(4,9),(5,3) |

The rest of each row is its Pascal parity from the only odd input, at position eight. At t=P−9 that parity is one exactly at positions 1,…,8 mod 16, because the bit of weight eight is the sole unset bit of P−9. This fixes all the local boundary values for the displayed updates, independent of P≥16. Thus at P−1 the tape is entirely odd, and subtracting one and halving gives a translate of (4,4,4,4,1,0,…).

The **second** front for that cap-four tape has initial odd singleton at position four. For phases t=0,…,7 its nonbinary moving cells are respectively

    {(0,4),(1,4),(2,4),(3,4)}
    {(0,4),(4,3)}
    {(0,4),(1,4),(4,3),(5,2)}
    {(0,4),(2,4),(4,3)}
    {(0,4),(1,4),(2,4),(3,4),(4,3),(5,2)}
    {(0,4),(6,2)}
    {(0,4),(1,4),(7,2)}
    {(0,4),(2,4)}.

The first nine moving cells return to their starting row after those eight updates; cell eight stays binary. This verifies that all cells beyond the listed front are binary forever. The support lies in [−t,4], so the first contact row is P−5, phase three. Its nonbinary cells are (5,4),(7,4),(9,3), and the binary sites follow the parity equal to one in residues 1,…,4 mod 8. The new lists through the wrap are:

    P−4: (4,3),(5,4),(6,4),(7,4),(8,3),(9,2)
    P−3: (3,3),(9,2)
    P−2: (2,3),(3,2),(9,2)
    P−1: (1,3).

So this second odd seam renormalizes to a binary singleton. It has lifetime P and its last nonzero row is all ones by Pascal. The two seams and last clock take (P−1)+(P−1)+P=3P−2 steps, and the two factors of two restore the final all-four row.

At P=8 the separate cap-ten witness (10,5,10,0,0,1,3,6) gives (3,5,9,1,1,1,1,1) at row 7, (2,2,6,2,2,2,2,2) at row 14, all fours at row 21 and zero at row 22. Direct cyclic integer checks reproduce the two-seam family for P=16 through 512.

## Deep-band geometry

On its one-sided periodic repetition, mark **all** heights at least two. No cap-10-through-14 tape can have a mark deeper than 3P−3, and the sharp tape has a full marked row at that depth. Thus the sharp worst-case wedge coefficient is

    binom(3P−2,2) · log_(1+1/c) N + O(1)

for the excess-multiplicity cost through top column N, once the start A is beyond c(3P−3). The [exact full-band ledger](https://github.com/eliottcassidy2000/math/blob/c6cdb847c37b454190755d0cc72e413852d486aa/research/gilbreath_periodic_top_band_wedge_logarithmic_exact_cover_20261214.md) applies literally: larger-than-necessary cones over a full depth row upper-bound every tape, and the witness requires precisely that row. The intermediate palette matters: the deepest required band is height four, not height ten.

The older [Rule 30 wrap-prefix atlas](https://github.com/eliottcassidy2000/math/blob/17fec889c635afcdee6d7750133e3a2f18e07287/01-canon/theorems/THM-3493-rule30-dyadic-wrap-atlas.md) suggests preserving the whole phase at a wrap instead of tracking only an amplitude. Here the two eight-phase moving fronts are the exact retained state. The argument is cyclic and synthetic; it does not give a frontier for the primes or prove Gilbreath.

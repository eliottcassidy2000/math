# The bounded reflected Gilbreath lift has no prime translate from depth six onward

The [height-16 reflected lift](https://github.com/eliottcassidy2000/math/blob/842b7f1b2beedfd77dcf7e75630b2729a0089cef/research/weil-gilbreath-reflected-flag-bounded-sixteen-lift.md) is an infinite **integer** reverse history. At every depth d≥6, however, its entire outer row cannot be the half-gaps of primes greater than 3, **even after any uniform integer translation of the row**. This is a mod-3 obstruction, and does not require that the primes be consecutive. Other reflected lifts are not covered.

## Exact outer-row profile

In the construction, for j≥4 the even column C_j is obtained by j−4 applications of the backward time-XOR difference to C_4. Here C_4(t)/4 is the indicator of {1,2,3,4}, with zero at negative time. Therefore

    C_j(d)/4 = sum_(u=1 to 4) binom(j−4,d−u) mod 2.

For 4≤j<d all four indices exceed j−4, hence C_j(d)=0. At j=d only u=4 contributes, with value one. At these depths the rightmost padding begins with C_0,C_1,C_2,C_3=(4,10,0,16) and its last entries include the exact contiguous fragment

    (16, followed by d−4 zeros, followed by 4).

This uses only d≥6, so there are at least two central gaps.

## Prime compatibility is destroyed by both ends

A uniform integer translation by a would make these full gaps

    2a+32, followed by d−4 gaps of 2a, followed by 2a+8.

If these are gaps of primes greater than 3, the repeated central gap forces 3|a: even two consecutive copies of any nonzero step modulo 3 visit all three residues. The residue r of the central primes is therefore constant and nonzero. The prime immediately before the left flanking gap has residue r−2, and the prime immediately after the right flanking gap has residue r+2. These cannot both be nonzero, since the two flanking gaps each have residue 2. This excludes every translation without any prime-gap growth assumption.

The mechanism is the residue version of keeping two named boundaries: a plateau alone can become prime-admissible modulo 3 by translating it, and each single flank then leaves one allowed residue; keeping both flanks kills the compatibility. The proof only concerns the specific bounded construction and uniform translations, not a classification of admissible reflected tapes or an unbounded prime-wall shelf proof.

## The exact-terminal variant has the same prime obstruction

The [exact terminal (0,0,1,0,0) construction](https://github.com/eliottcassidy2000/math/blob/bb9160b9879c5cc2dbdd00229c51f981eeddbfef/research/gilbreath-exact-00100-reflected-bounded-sixteen.md) has the same bulk head and first four padding columns from depth 6 onward; the variant changes the last two diagonals, not this prefix. Columns 4 and 5 are both zero for every such depth. These two repeated half-gaps force a≡0 mod 3 for any prime realization after translation. With that residue fixed, already the cumulative first seven doubled entries visit all three classes, at indices (counting zero at the beginning) as follows:

    depth mod 4      residue 0    residue 1    residue 2
           0             0            4            3
           1             0            2            1
           2             0            7            1
           3             0            5            2

These checks are independent of the right-edge pulses. In fact they exclude both displayed bounded constructions whenever their shared bulk prefix and any two consecutive zero half-gaps are retained. They do not exclude a different even-padding design that changes that bulk prefix or avoids a pair of zero half-gaps.

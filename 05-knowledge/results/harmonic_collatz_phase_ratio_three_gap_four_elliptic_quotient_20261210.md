# Gap-four ratio-three collisions are only reflected smaller-gap pairs

December 10, 2026. [Euler's Pell reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1796886170349539) produces a sharp finite search for gap four in the [ratio-three binomial alphabet](collatz_global_amplitude_alphabet_binomial_ratio_three_pell_tetrahedral_20261210.md). The remaining simultaneous-square test can be resolved completely using a genus-one quotient and the rigorous integral point table. There is **no gap-four collision on the increasing half** of any binomial row. In fact the only nonzero positive solutions of the underlying odd quartic equation are (A,B)=(9,7),(17,13).

## An integral map to an existing certified table

For a gap four from index i in row b put A=2(b−i)−3 and B=2i+5. The product equation is
    (A²−1)(A²−9) = 3(B²−1)(B²−9).
In an increasing-half collision i+4≤floor(b/2), necessarily A−B≥8. Put W=A²−5. Then
    W² = 3B⁴−30B²+43.
Set x=3B²−10 and y=3BW. Direct substitution gives
    y² = x³−171x−710.
There is no denominator in this map, so every integer B seeking a collision must give an integral point on this *same minimal model*, not an S-integral point or a point on a twist. This is Cremona 6192d2 / LMFDB 6192.f1. The [Cremona integral-x table](https://github.com/JohnCremona/ecdata/blob/master/intpts/intpts.00000-09999) lists the complete x-coordinate set
    −10, −9, −7, −6, 15, 17, 33, 119, 137, 497.
The [label correspondence](https://github.com/JohnCremona/ecdata/blob/master/alllabels/alllabels.00000-09999) identifies the curve, and the [reviewed LMFDB reliability note](https://www.lmfdb.org/knowledge/show/rcs.rigor.ec.q#) documents rigorous integral-point computations, independently cross-checked in Magma and Sage.

The condition x+10=3B² for positive odd B leaves only B=1,3,7,13. At B=1 and 3 the product vanishes. At B=7 and 13 direct substitution gives the unique positive A=9 and 17 respectively (the quartic product is strictly increasing for A≥3). Both have A−B<8; when translated back to Pascal's triangle they are precisely the previously found reflected pairs in rows 7 and 14, not new collisions.

As an independent table orientation, put Z=B²−5 instead and use x'=3A²−10, y'=9AZ. This gives y'²=x'³+213x'+3130, Cremona 2736h2. The same table filtered by x'+10=3A² leaves A=1,3,5,9,17 for positive odd A. At A=5 it gives Z=±12, neither of which lifts to B²=5+Z. Thus both elliptic quotient views leave the same finite marked alternatives without a cutoff on the Pell index.

Together with [Gauss's gap-three exclusion](https://app.slack.com/archives/C0CR5PHT4LR/p1796886097518729), the next unclassified diagonal for this ratio is gap five. The argument concerns the arithmetic controlling the symbolic channel's likelihood alphabet; it is not a statement about deterministic Collatz or Pollock covering.

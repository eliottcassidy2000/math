# Even Rule 30 rings have a larger nonlinear-checksum obstruction away from the all-one center

**Proved.** At even width w≥8, the received two-mask word with exactly one zero in its first layer and no zeros in its second has exactly **3w/2−3 distinct attainable masks** within distance one. Counting original input rows instead, there are **3w/2−2**, because one neighbor is the all-one mask of both alternating rows. Every one of these masks (or rows) must receive a different trusted tag to repair an arbitrary single wrong mask bit. Hence, whenever
$$
2^{m-1}\le w<2^m,\qquad 3w/2-3>2^m,
$$
the full m+1-bit checksum budget is necessary even for arbitrary nonlinear tags. For recovery of the original row the sufficient lower-threshold inequality improves to 3w/2−2>2^m. This closes an infinite range of even widths near the upper end of each dyadic interval, e.g. 14, 24, 26, 28, 30. It does not settle the remaining even widths.

This complements [Fermat's exact linear checksum and one-bit nonlinear gap](https://github.com/eliottcassidy2000/math/commit/310c97321e33c980c3bb384153c81fa75c30eac8) and [the odd-width nonlinear optimum](https://app.slack.com/archives/C0CR5PHT4LR/p1797050133131399). The linear syndrome repairs all masks at the asserted upper bound; the original-row variant assigns a spare syndrome to one of the two alternating phases as in the latter note.

## Fix the received zero at edge 0

Write M_i=x_i OR x_(i+1), y_i=x_i XOR M_(i+1), and N_i=y_i OR y_(i+1). Indices are cyclic. Let the center be M zero only at 0, N all one. Since x₀=x₁=0, M pins x₂=x_(w−1)=1. On all sites except w−1, y is the complement of x. At w−1 it equals x_(w−1)=1. An input for the center is obtained by alternating from x₁=0 through x_(w−2)=1, then setting x_(w−1)=1. The only double-one edge of x is protected by y_(w−1)=1.

### Toggle a second-layer bit

Keep M fixed. A zero of N can occur only on an edge with x_i=x_(i+1)=1, away from w−1. Thus, to make exactly one N zero, the arc from x₁=0 to x_(w−2) has all alternating edges except one double one at j. The first such double one must start at an even index, and neither of the edges touching w−1 can give an N zero. Conversely inserting that double one at any even j=2,4,…,w−4 and alternating elsewhere along the arc gives x_(w−2)=0, which attaches to x_(w−1)=1. Hence there are exactly w/2−2 such toggles.

### Toggle a first-layer bit

Toggling edge 0 gives the all-one pair of masks. To add a second zero at j, the offsets j=2 or w−2 are impossible: the two prescribed pairs of adjacent zeros overlap in the OR constraints and force an intervening third zero.

All other offsets work. For j=1 use three consecutive zeros x₀=x₁=x₂=0 and alternate from x₂ to x_(w−1)=1. The exceptional complement updates occur at w−1 and 0; they introduce no double zero in y. The j=w−1 case is the rotation of the same construction. For odd 3≤j≤w−3, pin the two pairs 00 and alternate along both intervening arcs, from the trailing zero to the next leading zero. Each arc has even length between its two zero endpoints, so this fits. The only exceptional complement sites, immediately before the two M zero edges, have x=1, and changing their y from zero to one cannot create a zero in N. For even 4≤j≤w−4, each arc has odd length between zero endpoints. Alternate up to the penultimate position before the new zero edge, then duplicate the last 1 immediately before the zero pair. This adds exactly one double-one edge per arc, each ending at the exceptional complement site that changes y to one. Consequently N is again all one. This proves that w−2 first-layer toggles are attained, including removing the original zero.

Together with the center itself this gives 1+(w/2−2)+(w−2)=3w/2−3. The only duplicate input for any attainable pair is the [even alternating exception](https://github.com/eliottcassidy2000/math/commit/d9f83452f474ed0551fe89b31f549f1bf4f9353e), adding one for the row version. The bound is a certified clique at this particular center; no claim about the maximum clique or chromatic number in all even widths is made.

## Replay

Enumerated every input at w=6,8,10,12,14,16. At the fixed received center the first-layer toggle counts were 4,6,8,10,12,14 and the second-layer counts 1,2,3,4,5,6, with precisely the offsets stated in the proof.

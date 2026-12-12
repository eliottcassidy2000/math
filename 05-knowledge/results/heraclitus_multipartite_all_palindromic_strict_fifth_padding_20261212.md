# Strict fifth-moment padding for all palindromic active patterns

2026-12-12. **PROVED in the integer marked-moment chart.** Beyond [Euler's five separated pairs](https://github.com/eliottcassidy2000/math/commit/6b7506f0dd8aae437b0548e502448c959fa060a2) and the [zone-count lower bound](https://github.com/eliottcassidy2000/math/commit/5911a8f5811f43a115b0423fbf2f5e52015a6f85), the two mixed palindromic shapes (3,2,3) and (2,4,2) have strict realizations. Consequently all palindromic compositions at degree five allow arbitrary singleton padding. Nonpalindromic degree-five shapes are not addressed here.

The rows below are centered about zero. Bars separate blocks of matched sum. Both rows in each example are strictly increasing and there is an open numerical interval between any two consecutive blocks common to the two rows.

```
(3,2,3)
A: -204 -185 -157 | -2  2 | 157 185 204
B: -205 -183 -158 | -4  4 | 158 183 205

(2,4,2)
A: -40 -38 | -19 -1  1 19 | 38 40
B: -41 -37 | -16 -10 10 16 | 37 41
```

All powers through degree five agree. The degree-six differences A−B are respectively −392774054400 and −359251200. In both examples the prefix-sum differences are nonzero exactly at their five internal cuts. To verify without computing signs, check each block sum and use the mixed-chart uniqueness theorem: one extra equal internal cut, together with the equal moments, would reconstruct both rows from the same readings. This applies also after padding. To pad, dilate by a common integer to fit any desired number of distinct common integer entries at each open seam (or before/after all blocks), then translate to positivity. Translation preserves all matched moments; inserting common entries preserves every difference and the sign of separation. The two mixed shapes, the single six-block (the [degree-five ideal seed](https://github.com/eliottcassidy2000/math/commit/284f14269cc9069b84539584e758f409880e2cb6)), and the five-pair shape exhaust the palindromic compositions of the excess 5, with one added to each composition part for its active block length.

## How to find the two mixed witnesses

Each row is reflection-symmetric, so it remains to match powers 2 and 4.

- For (3,2,3), take the triples centered at c with offsets (-25,3,22) and (-24,1,23), and their negatives at the other end. The offset differences at powers 2 and 3 are S=12 and Q=−3294; the offset power-four difference is S times half the sum of their power-two values, since both triples have zero sum. In the central pair let the radius-square difference be −S and the radius-square sum be R. Matching power four reduces to R=6c²+4cQ/S+(1118+1106)/2. At c=182 this is 20, and the radii 2 and 4 satisfy both requirements.
- For (2,4,2), take central quartets ±{1,19} and ±{10,16}. Their positive-radius differences at powers 2 and 4 are 6 and 54786. At the two exterior centers ±c let the radii be 1 and 2, respectively for A and B. Their squared-radius difference is −3, with sum 5. Thus power two cancels and the power-four equation becomes 54786=6(6c²+5), solved by c=39.

## A parity limit on the reflection trick in even degree

With strict common numerical seams at all active block boundaries, the zone-count lower bound of d+z unmatched entries is tight in cardinality: the active profile has exactly d+z entries, hence it cannot share any value inside those zones when matching powers through d. Thus two profiles separately symmetric about the same center cannot use this method if their middle active block has odd size (and their block sequence is palindromic), since both would contain the same center. This rules out that particular symmetry construction for the degree-six shapes (2,5,2) and (3,3,3), not the shapes themselves.

# Any different minimum at 3617 must use at least two new step cosets

For the equal-ratio width-eight prefix, the [disjoint 451-tile minimum](https://github.com/eliottcassidy2000/math/blob/1016206065fbb6a3594bc91590e5e0876d7e1612/research/gilbreath-full-continuations-multiplicative-tiling-exact-minimum-helly.md#addendum-the-disjoint-minimum-at-3617-is-unique-on-the-wheel) uses one step coset with step −6 removed. **Even allowing overlaps, no minimum can differ from that cover using steps from just one additional coset.** This is a support restriction, not full uniqueness of overlapping minima.

Take discrete logarithms modulo 3616 with generator 3, subtract the log of −6, and use step coordinates t+8u with t in 0,…,7 and u modulo 452. For the tile logs E=(0,18,1,36,2085,19,2055,54), let E_j denote the unique log of color j mod 8. An address of color j has the coordinate obtained by subtracting E_j and dividing by 8. A new step of color t with coordinate u lands at u+d_j(t), where
```
d_j(t) = (t + E_(j−t mod 8) − E_j)/8 mod 452.
```
The step −6 is coordinate (0,0). Its full tile is in the prefix, so a 451-step minimum does not use it (else we could remove a branch and contradict minimality). Also steps are distinct and nonzero by the same minimality argument. Restore this tile, bringing the total to 452.

The normalized prefix contains no address outside the restored tile in colors **0,4,5**. Call these the clean colors. Each of the 452 steps contributes one address per color, so in each clean color all 452 points are hit exactly once. In the other colors all but the listed additional prefix points must be hit.

Assume the normalized selected steps now live in colors 0 and t≠0. Let R be the coordinates of removed base steps (not containing 0) and S those of the new color. At each clean color exact coverage gives S+d_j(t)=R, hence S is invariant under the differences among the three clean shifts. The computation is:
```
t     d_0 d_4 d_5    gcd with 452 of both differences
1     257 450 196    1
2       7 450 194    1
3     261 448 194    1
4       5 448 192    1
5       3 253 192    1
6       3   3 449    2
7       1 257 199    2
```
For the first five rows S is empty or the entire wheel, and the latter would remove coordinate zero. In the last two S is a union of parity classes. A nonempty proper choice consists of one whole parity class. But d_7(6)=196 and d_7(7)=196 are even, while the clean shifts are odd. In color 7 this shift misses an entire parity class of 226 addresses; the prefix adds only one address outside the restored tile to that color. Contradiction. Hence S is empty in all cases.

For direct verification of the short table, form E_j by sorting the eight displayed logs by residue mod 8; at the eight prefix colors the extra counts outside the restored tile are (0,1,3,1,0,0,2,1), obtained by taking logs of the 16 prefix addresses in the linked note. The distinction is between three exactly covered colors and five that can tolerate a few overlaps, akin to the difference between a named overlap constraint and a pooled count. This remains a synthetic wheel result.

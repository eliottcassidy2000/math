# Full-deadline saturation has a unique seed above the width budget

In a width-d absolute-difference corridor with a binary right wall having a one in each g consecutive times, put L=d+g−1. An initial cap M gives deadline (M−1)L. [Gauss's exact saturation result](https://github.com/eliottcassidy2000/math/commit/ee5599fb4ed8ca667bcdaaed09d45970b66bd479) gives existence for M≥4 exactly when g≥G(d). Here is a seed classification for large caps, including even caps and arbitrary such walls. This is not an arithmetic assertion about finding a wall in consecutive-prime data.

**Theorem.** If M≥4 and M>L, every seed attaining the full deadline, for any allowed wall, must be (M,0,…,0). This one seed does attain the deadline with a suitable wall whenever g≥G(d). For the unit wall this proves uniqueness for every dyadic d at all even caps M>d, extending the [odd-cap uniqueness theorem](https://github.com/eliottcassidy2000/math/commit/5b170ee0cf7863d5eb301cf04ea44e3dbb92b305). The inequality M>L cannot uniformly be weakened to M≥L.

**Proof.** Saturation of the first three drops forces the initial alphabet to be {0,M} and the row immediately before the first drop, at time L−1, to be (M,1,…,1) in the interior. These are the first-band and first-transition conclusions of Gauss's saturation proof. Suppose some non-leftmost starting column is M, and take the rightmost such column. To its right every starting entry is zero and the certified wall is binary, so these columns are binary forever. The selected M column can then lose at most one per tick; at time L−1 it is at least M−(L−1)>1, contradiction. Hence all but the first entry start zero, and the first must be M. For existence use the known periodic Lucas packet.

At d=M=4 and g=1, the three distinct full-deadline seeds are (4,0,0,0), (4,4,0,4), and (4,0,4,4). This proves the strict threshold in the uniform statement cannot be relaxed. In the dyadic unit-wall model further finite counts are:
- width 8, caps 4,6,8,10: 39,12,7,1 seeds;
- width 16, caps 4,6,8,10,12,14,16,18: 8,487,2,420,1,314,388,176,120,60,1 seeds.

For these even-cap counts every saturated seed comes from {0,M} by the cited alphabet lemma; evaluate that bank through time d(M−1)−1 using the in-place left-to-right difference update and retain seeds with leftmost height at least two. The counts are finite observations, not a general formula at or below the threshold.

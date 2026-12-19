# One near-maximal Gilbreath append: exact time to recover a hole-free edge

This extends [the maximal versus near-maximal slack transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/a121aa8612fb71afe19bb41a284c81ceaf2421b3/abstract-concepts/gilbreath-gap-hole-slack-maximal-append.md). Start with a hole-free anchored edge of L drivers (all slacks nonnegative). Use one near-maximal passing half-gap U−1, then choose at each step either of the two uppermost passing half-gaps, U and U−1, with U recalculated from the current edge. Each of these two choices preserves apex one in the synthetic model, whether or not the current slack vector is nonnegative.

**Theorem.** After the first U−1, maximal appends always restore a hole-free edge in at most L−1 further steps. The bound is sharp, attained when every original slack is zero. More strongly, for any original nonnegative slack vector, at a time when maximal-only continuation has not recovered, no mixture of the two upper appends could already have recovered. Thus the criterion below is an exact earliest-recovery test within this two-choice model.

## Reverse the slack register

Index the slacks by distance j from the terminal end, and write their generating polynomial R(z). Put u=z/(1−z). If e=0 denotes a maximal append and e=1 a near-maximal append, the cited transfer becomes
```
R_new = u R + e(1−u²),
```
truncated to the new length. The identity is coefficientwise: the new terminal slack is e, each old coordinate receives its old reverse-prefix sum, and the correction at new coordinate j≥1 is −e(j−1). Truncation does not interfere with later valid coefficients because every subsequent multiplication by u shifts degree upward by at least one.

After the prescribed near-maximal append and k further maximal ones,
```
R_(k+1)=u^(k+1) R_0+u^k(1−u²)
          modulo z^(L+k+1).
```
In particular the new source at degree k+h, 0≤h≤L, for k≥1 is
```
binom(k+h−1,h) − binom(k+h−1,h−2).
```
A binomial coefficient with negative lower index is zero. Its sign is nonnegative exactly for h≤k+1, since the ratio of the second coefficient to the first is h(h−1)/(k(k+1)). At k=0 the source is 1−z²/(1−z)², so it is nonnegative at degrees zero and one, and negative from degree two onward. The homogeneous contribution u^(k+1)R_0 is nonnegative, which proves recovery at k=L−1, including L=1. If R_0=0, the last available coefficient stays negative for every k<L−1, showing sharpness. This old edge is an actual synthetic integer edge: zero slacks give the powers-of-two drivers 2^(L−1),…,1, realizable by positive back-substitution along the edge.

## Why a second near-maximal choice cannot accelerate recovery

If maximal-only continuation still fails at time k, a negative coefficient must have degree j>2k+1, because the original source has no negative coefficient lower than that and the homogeneous term is nonnegative. Any additional near-maximal choice contributes u^m(1−u²) with 0≤m<k by that time. Its coefficient at the same j is negative as well: its first negative index is 2m+2 and every later index is negative. So that coordinate cannot be repaired by making other upper choices earlier. In particular a simple sign test on the displayed polynomial gives the earliest possible recovery, not merely a bound for one schedule.

There is no assumption that actual consecutive primes choose either upper gap. This is a sharp synthetic hole-recovery law, not a proof of Gilbreath. The use of a signed source whose first visible coordinate moves with its age joins the [first-arrival versus parity distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cap-three-single-contact-dyadic-delay.md) to Hardy's [repeated contact versus synchronization](https://github.com/eliottcassidy2000/math/blob/ce91f3ca7d84e01ee6f7621055c87d813362edf5/research/gilbreath-repeated-first-zero-fold-banks-exact-cost.md).
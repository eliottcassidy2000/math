# Translation parity closes 1024 rows at 65024

The unrestricted additive-seam minimum on F₂^10 is **65,024**. Every optimal mask consists of eight parallel affine seven-flats. The next total after the optimum is **at least 65,056**.

Use the [1024 convex fiber-deficit proof](https://github.com/eliottcassidy2000/math/blob/1165a46dcff0ec62325d4571e62e7ea401d821fa/research/additive_seam_1024_convex_fiber_caps_high_subspace_20261213.md). We strengthen its concluding high-subspace restriction by summing physical plane parity. All counts below are for arbitrary row covectors.

## A translation inequality for an arbitrary subspace of directions

For a direction d, let f_d(x) flag that the pair x,x+d is bad, so its endpoint support has size A=2m_d. Take any linear subspace U containing d and put u=|U|, q=2^r, M_out=sum_{e outside U}m_e. For e outside U, plane parity on x,x+d,x+e,x+d+e gives over F₂
    f_d(x)+f_d(x+e)=f_e(x)+f_e(x+d)+f_(d+e)(x)+f_(d+e)(x+d).
If the left side is one, at least one right-side flag is one. Sum in x and then over e outside U. The right gives 8 M_out, since translation preserves sums in x, sum_x f_e=2m_e, and adding d permutes the exterior directions.

The left counts the ordered pairs of vertices in different U-cosets with unequal flags. If A_i counts support endpoints in each U-coset, this is
    2A(q−A) − 2 sum_i A_i(u−A_i).
Cauchy–Schwarz gives sum_i A_i(u−A_i)≤(u/q)A(q−A), with equality only for equal support counts among cosets. Thus
    M_out ≥ A(q−A)(1−u/q)/4.                 (★)
This is a physical consequence of the six edges of each binary two-plane. It does not assume that a bad mask is itself translation-invariant.

## Excluding the whole nonoptimal-half branch through 65054

Any board containing an optimal 512-half costs at least 65024 by the cross-cost theorem. Equality is the matched join of eight common fibers. Any strict departure in that same branch costs an extra at least 6·64=384 by the sharp one-row gap.

Suppose instead no optimal 512-half occurs and M≤65054. Every half then has at least 16164 errors. The earlier integer replay gives minimum 65058 on 49≤m≤357, so each direction has either m≤48 or m≥358; the directional ceiling is m≤M−64656≤398. At least one high direction occurs by half averaging. The linear-code triangle inequality shows distinct high d,e satisfy m_(d+e)≥716−398=318, hence are high as well. Together with zero these directions form a subspace U. If b=|U|−1, then
    M≤398b+48(1023−b),     M≥358b.
As already M≥64656+358=65014, these inequalities force u=64 or u=128.

For any high d, 716≤A≤796. The product A(1024−A) is decreasing there. At u=64, (★) gives M_out≥796·228·(15/16)/4=42536.25; meanwhile M_out≤65054−63·358=42500. At u=128 the lower bound is 39700.5 while the upper bound is 65054−127·358=19588. Both contradict the existence of this branch.

The three-bit pullback attains 65024. By the forced optimal half and matched-join equality, the mask is the equality relation on a rank-three quotient, with [10 choose 3]_2=6,347,715 possible named masks. Every total strictly between 65024 and 65056 is ruled out; odd totals are impossible by plane parity. No claim here that 65056 itself is attainable.

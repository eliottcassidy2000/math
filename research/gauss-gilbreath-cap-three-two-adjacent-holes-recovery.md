# Cap-three Gilbreath frontier: at most two negative slacks, and sharp two-step recovery

Extend the [cap-two classification](https://github.com/eliottcassidy2000/abstract-structures/blob/9e6bc73239b75bd88f8e4fb04f295b04e4270fff/abstract-concepts/gilbreath-cap-two-single-hole-creating-append.md). Start from a hole-free driver list a with entries 0,1,2,3; thus a_i≤1+Σ_(j>i)a_j. Append any passing x, giving the new drivers b₀=x, b_(i+1)=|b_i−a_i| with b_L≤1. Use the notation s_i=1+Σ_(j>i)b_j−b_i for the new slacks (including b_L). The following is an all-width statement:

- Negative slacks can only be −1.
- There are at most two, and if two occur they are adjacent. Their heights are exactly **6 then 3**, and after that 3 the heights contain exactly one 1, with all other entries zero.
- One negative slack always repairs after one maximal append. Two repair after one maximal append except when the entire suffix after their 3 is exactly **(1,0)**, in which case exactly two maximal appends are required.

The old cap is on every driver, not a guarantee that the next edge also has cap three.

## Before and after the first small height

Let k be the first index with b_k≤3. Beyond it the heights cannot leave [0,3]. A negative slack among them requires b_i≥2. If b_i=2, everything after must be zero, so its input driver must be 2 with all later drivers zero (or b_i would be final); both contradict the hypotheses. The case b_i=3 with a zero suffix is excluded identically. The only possible small negative slack is therefore −1 at a 3 with exactly one later 1. It is unique. Its suffix must contain a zero: otherwise it is just a terminal 1 and the old edge ends with driver 2. More explicitly the old suffix at a small negative has one of the forms (2,1,0*) or (3,0*,1,1,0*), as one sees by following the first next height 1 or 0. The final 1 must be extinguished in both cases to preserve the old slack.

If k>0, at the crossing the fold is subtractive and
```
s_(k−1) = 1 + Σ_(j>k)b_j − a_(k−1).
```
At any earlier place s_i−s_(i+1)=b_(i+1)−a_i≥1, because b_(i+1)>3. The crossing slack could be −2 only if its driver is 3 and everything after b_k is zero. If b_k is not final, pick up the old driver b_k that kills it: old hole-freeness would force b_k≤1, and then the preceding 3 could not have old slack ≥0. If b_k is final, the last driver 3 already contradicts old hole-freeness. In the same way crossing driver 2 with zero future mass cannot make slack −1: the killing driver b_k must be ≤1, but then the predecessor height b_k+2 never exceeds 3. The only crossing negative therefore has driver 3 and exactly one unit of mass after b_k. It is −1. If there is also a small negative, its 3 must be b_k itself (all later mass is one), so b_(k−1)=6 and the two negatives are adjacent.

A lone crossing negative also has a zero after it: if the entire future were just b_k and terminal 1, then with b_k=1 the intervening driver is 0 or 2, neither allowing the old crossing 3 and a hole-free end; with b_k=2 the intervening driver is 1 or 3, also impossible; b_k=3 would give the already excluded small-negative terminal case. Thus in every one-negative case a zero downstream provides at least one unit of positive slack.

## Recovery

A maximal append takes suffix sums of the slacks. If there is one −1, the downstream zero pays it; all other slacks are nonnegative. In the two-negative case the positive downstream slack mass is at least two except for suffix (1,0), which has slacks (0,1). Then the final four slacks are (−1,−1,0,1). Before them, the strict increases going backward allow at most one zero and all earlier slacks are positive (in fact the increment just before crossing height 6 is at least three). One maximal append leaves a negative and the second repairs it. The seed drivers (3,2,1), appended with 6, attain the two-step bound.

Exact replay on all old lists of length ≤7 found 5,249 one-negative exceptions; 258 two-negative cases repaired after one maximal append, and 341 needed two. The proof is not restricted to the replay width. Neither this cap nor the choice of maximal appends is asserted for actual prime edges.

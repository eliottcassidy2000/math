# The equal-strength matched-TV gain plateaus at one sixth

This closes the high-TV band left open in [Gauss's equal-strength curve](https://github.com/eliottcassidy2000/math/blob/1474520fd918ea514bfe156d7df1a8308fd8d921/research/gauss-broadcast-equal-strength-matched-tv-two-read.md). At joint matched-star TV allowance δ≥2/9 the exact gain is **1/6**, with all leaves still required to have the same one-shot contrast. The witness at δ=2/9 already gives 1/6, so only an upper bound independent of TV is needed.

Let d be the common contrast. Fix an adaptive policy beginning with A and using B,C on its two branches. With the fair root incorporated into the joint distribution, use signed likelihood vectors u_B^0,u_B^1 over B's outcomes for the two A branches, and likewise for C. Since u_B^0+u_B^1 is the signed singleton vector, its L¹ norm is d. The reverse triangle inequality gives
`||u_B^0||₁−||u_B^1||₁ ≤ d`.
Apply the reflected inequality at C. The adaptive accuracy minus the average accuracy of fixed AB and AC is one quarter of the sum of these differences. Hence its gain over the best fixed pair is at most d/2. This is the same contrast-only mechanism as [Hardy's high-floor bound](https://github.com/eliottcassidy2000/math/blob/069148d38f5d6f71a5b6c1acfc801eda1163b0/research/hardy-broadcast-high-channel-floor-tv-plateau.md), now imposed on the starter as well.

The starter alone scores (1+d)/2. The adaptive gain over the starter is at most (1−d)/2 because accuracy cannot exceed one. A fixed pair retains either adaptive branch's improvement, so the gain over the best fixed bank is at most half of this, namely (1−d)/4. The maximum of min(d/2,(1−d)/4) is 1/6 at d=1/3. This matches Gauss's endpoint at δ=2/9 and remains attained for every larger allowance.

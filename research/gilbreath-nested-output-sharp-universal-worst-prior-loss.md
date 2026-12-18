# The sharp nested price for actual worst-prior output information is 1/log 2

[Euler's attaining nested bank](https://github.com/eliottcassidy2000/math/blob/a7873677822c958d2e2bcc5bd57aa79c54ea4d9a/research/gilbreath-nested-bank-worst-prior-information-loss.md) has actual worst-prior information loss asymptotic to L/(e n log 2). This note proves that **no nested interval schedule can beat it**. A single narrow outlier is not charged at the uniform-reconstruction price; the argument first controls the number of large bins and then charges their possible refinements.

Fix the log span L>0, keep a lossless bottom output bin, and insert the remaining boundaries one at a time. The deadlines range continuously across the span. Let D_n be the supremum over input priors of I(deadline; exact output | reported bin) after n bins on the log span. Then
```
 inf over nested schedules of limsup n D_n = L / (e log 2),
```
attained by the depth-dependent longest-gap rule. The [unrestricted interval optimum](https://github.com/eliottcassidy2000/math/blob/583eeb2470554a8cf3d0c6b6ed300503a6769121/research/gilbreath-output-interval-partitions-sharp-minimax.md) is L/(en) to first order, so the relative price is exactly 1/log 2. Arbitrary noninterval encoders are not included.

## First charge a positive fraction of large bins, not the largest bin alone

Normalize log lengths to sum one; write l_i=δ_i/L. Suppose limsup nD_n is finite. The largest log bin width is O(1/n). Indeed, in a bin [a,b] choose a prior giving equal weight to its arithmetic midpoint and right endpoint. Conditional on landing in that bin the two inputs have posterior weights bounded away from zero, and the suffix laws are uniform on the first half versus the whole bin. The within-bin information is bounded below by an absolute positive constant, while the bin report probability is at least (b−a)/(2b), comparable to its log width at fixed L. This supplies the claimed maximum-size bound even for irregular partitions.

Fix c>0. If along a subsequence at least εn bins have l_i≥c/n, then
```
 limsup nD_n ≥ cL/e.
```
To see this, use just these t≥εn bins. In each [a_i,b_i] put its prior atom at q_i=a_i+(b_i−a_i)/e, sharing weight (1−α)/t uniformly. Put extra weight α=n^(−1/2) at the top endpoint, as in the [static minimax construction](https://github.com/eliottcassidy2000/math/blob/583eeb2470554a8cf3d0c6b6ed300503a6769121/research/gilbreath-output-interval-partitions-sharp-minimax.md). The average KL against uniform-within-bin reconstruction is
```
 sum_i π_i (b_i−a_i)/(e q_i) ≥ (1−o(1)) cL/(en).
```
To convert reconstruction KL into actual information loss, subtract the marginal within-bin KL. All input rows in a later bin give uniform mass in the current bin. A current truncated row has marginal mixture fraction at most O_L(π_i/α), because the top atom supplies uniform mass α(b_i−a_i)/q_max. The within-bin chi-square inequality bounds the marginal KL by O_L(max π_i/α) times the sum of the truncated-row bin masses. Since max π_i=O(1/n), and that sum is O(1/n) by the maximum-width bound, the correction is O_L(n^(−3/2)) on this subsequence. This proves the claim. It matters that there are linearly many large bins; it would be invalid to charge a single outlier at the same coefficient.

## Sparse outliers cannot sustain the required entropy growth

If the displayed optimality statement failed, choose
```
 (e/L) limsup nD_n < c < 1/log 2.
```
The preceding lemma implies that at every sufficiently large n the number t_n of bins longer than c/n in normalized length is o(n). Call these bins heavy. Every bin, including a heavy bin, has length at most C/n for some finite C.

Compare stage n with n'=ceil((1+δ)n), for a fixed δ>0. Descendants of initially nonheavy bins never exceed c/n. Every split in such a descendant grows length entropy by at most (c/n) log 2. All splits of heavy ancestors together contribute o(1), even if the schedule spends nearly every insertion there: if ancestor i is split s_i times, splitting its mass l_i into s_i+1 pieces increases entropy by at most l_i log(s_i+1). Jensen bounds their sum by
```
 (C/n) t_n log(1+(n'−n)/t_n) = o(1).
```
Thus H_(n')−H_n≤cδ log 2+o(1). Summing at geometric time indices gives limsup H_n/log n ≤cδ log 2/log(1+δ) on that sequence. For sufficiently small δ this is strictly below one. But the maximum-length bound gives H_n≥log n−O(1). This contradiction proves the universal lower bound, including adaptive schedules.

The attaining longest-gap schedule already has n max_i l_i→1/log 2. The [uniform-reconstruction bound](https://github.com/eliottcassidy2000/math/blob/a12247c9d19313d66ae963b628f21270e9faf380/research/gilbreath-deadline-output-exact-bin-budget.md) is asymptotic to L max_i l_i/e and upper-bounds the actual information loss by the conditional KL chain rule. This proves attainment and completes the nested minimax comparison.

The main new step is the geometric-time entropy bound: a vanishing fraction of isolated large bins can be cheaper for an adversarial prior, but it cannot account for a positive proportion of the entropy increment on geometric time scales. This is the continuum nested deadline channel, not a prime-gap estimate.

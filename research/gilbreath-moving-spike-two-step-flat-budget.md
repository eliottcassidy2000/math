# The moving-spike height bound grows more slowly than Fibonacci

Let D be absolute neighbor difference, b a real background of range R, and u a binary pulse word. The [signed Fibonacci bound](https://github.com/eliottcassidy2000/math/blob/f2a5dc57fe9fc428764455256dc1e52753133c1c/research/gilbreath-moving-spike-fibonacci-signed-threshold.md) makes the output at every depth ≤d follow its full affine Rule 90 chart. A two-step constraint sharpens that bound. Let
`B₀=0, B₁=1, B₂=2, B_t=B_(t−1)+B_(t−3)+1` for t≥3.
Then **H≥R B_d** suffices. The bounds begin 1,2,3,5,8,12,18,27,40, so the sixth depth costs at most 12R instead of 20R. Their exponential rate is the positive root of `x³=x²+1` (approximately 1.46557), smaller than the golden ratio. Neither growth rate is asserted sharp.

## Formal charts and the two-step bound

Normalize R to one by translating and scaling the background (if R=0 the chart is exact at every H). Work formally with linear functions of H, choosing the absolute-value branch at +∞. All slope-one intercepts have upper bound one: to create such a cell, subtract a nonnegative flat intercept from a slope-one intercept. Let A_t bound nonnegative flat intercepts and C_t bound the magnitude of negative slope-one intercepts at depth t. At one step C_(t+1) ≤ C_t+A_t.

For **two** steps the apex is flat exactly when the two outer input slopes agree, since the square of the XOR rule is the outer XOR. For arbitrary real x,y,z,
$$
\big|\,|x-y|-|z-y|\,\big|\le |x-z|.
$$
Apply this to the formal affine inputs at sufficiently large H. Because the outer slopes agree, the right side is constant and at most A_t when the endpoints are both flat, or C_t+1 when both are live. The left side is also constant there because the twice-differenced cell is flat. Consequently
`A_(t+2) ≤ max(A_t, C_t+1)`.
This controls the full continuum intercept, not merely its parity or symbolic sign.

Initialize with A₀≤1,A₁≤1 and C₀=0,C₁≤1,C₂≤2. Inductively C_t≤B_t and A_t≤1+B_(t−2) for t≥2, using the flat inequality and monotonicity of B. The live inequality then gives C_t≤B_(t−1)+1+B_(t−3)=B_t for t≥3. At H≥B_d every assigned slope-one output is nonnegative, and equal-slope outputs are exact absolute differences without any threshold. Induction through the actual rows proves full chart compatibility, including at equality. The affine chart is not an approximation to the unperturbed prime wall.

## Transfer and falsifiable next test

At the first step, the four-vertex XOR dictionary distinguishes 00 from 11 via their different intercept ranges. At the second step it does more: the shared middle cell cancels from the flat budget by the reverse triangle inequality. This is the mechanism giving the delayed recurrence. Compare the [four-tournament contact atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/0c59c9e61adfce42316ed7e0636cd5f4bceefa4e), the [guarded Fibonacci address analysis](https://github.com/eliottcassidy2000/abstract-structures/commit/291a66fa7208230e15f432bef683777c87b351a2), and [the graph-book overlap identity](https://github.com/eliottcassidy2000/math/blob/087161d74a0471d280602350d45eb3262255c593/05-knowledge/results/cauchy_erdos1033_600_triangle_degree_book_dictionary_20261212.md) only in the sense of subtracting shared information, not by formally identifying the models.

Exhaustive binary backgrounds and binary pulse words yield maximum negative *apex* intercepts 1,2,3,5,7,10,14,20,27 at depths 1–9. Since an arbitrary subcone of lower depth is itself an allowed cone, the running maximum gives the observed full-cone threshold in this binary model. At depth five this is already below the new bound, leaving room for exact geometric constraints or for nonbinary extremizers.

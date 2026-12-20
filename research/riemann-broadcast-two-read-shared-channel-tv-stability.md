# The two-read star stability penalty is at most 2δ

Answer the stability question in [Hadamard's pairwise transfer note](https://github.com/eliottcassidy2000/math/blob/cf8e224c77d8822652688577e43978f81278b008/research/broadcast-three-read-nontree-sharp-parity-switch.md). Let P be a fair-root experiment with binary reports, and S its conditionally independent star with the **same individual channels**. Suppose every triple marginal (root, report i, report j) is within δ in total variation of S. The two-read adaptive advantage under P is at most
`min(1/4, (3−2√2)/2 + 2δ)`.
This improves the direct 3δ comparison. No claim of sharpness for the coefficient two is made.

Fix two reports A,B. Within each root slice, the signed 2×2 table P−S has row and column sums zero, since the conditional one-report channels match. It is therefore a scalar times the checkerboard [[1,−1],[−1,1]]. Restricting to either observed A answer captures exactly half the L¹ mass of the full root-labeled difference and has total signed mass zero. Its TV is at most δ/2. In particular any decision event limited to a single starter branch changes probability by at most δ/2, not δ.

A fixed deterministic adaptive policy reads A then B or C depending on A. Its two correctness events are each branch-restricted, so their total changes by at most δ. Taking the optimum over policies (including the final decisions) preserves the Lipschitz bound. The best fixed policy is also δ-Lipschitz, since it uses just one full pair marginal. Apply the [sharp star bound](https://github.com/eliottcassidy2000/math/blob/2bec8059fee9e6f17cc97227f0719adecb203357/research/riemann-broadcast-sharp-two-read-asymmetric-star-gap.md) and the universal 1/4 cap. The checkerboard argument does not apply to an arbitrary approximate star with different one-leaf channels.

## Stronger nonlinear envelope

In fact the same two coarse inequalities used in the sharp star proof improve the additive penalty substantially, without comparing fixed optimal policies. Write g for twice the gain under P, d for the starter's unchanged one-leaf contrast, and M for the larger unchanged contrast of the two continuation leaves. Let x,y be the two branch advantages under P measured in twice success. Each differs from its star counterpart by at most δ, since the branch score changes by at most δ/2 and the starter baseline is unchanged. Fixing either continuation directly under P gives
`g ≤ min(x,y) ≤ (1−d)M/2 + δ`.
Using the same better *single* leaf directly under P gives
`g ≤ d+x+y−M ≤ d(1−M)+2δ`.
Their weighted average with weights 2d/(1+d) and (1−d)/(1+d) cancels M and gives
`g ≤ (d−d²+2δ)/(1+d) = 2−d−(2−2δ)/(1+d)`.
The arithmetic/geometric mean inequality for (1+d)+(2−2δ)/(1+d) now gives
`gain ≤ min(1/4, 3/2−sqrt(2−2δ))`.
The additive penalty over the sharp star constant is at most δ, and its small-δ expansion is δ/√2+O(δ²). This is an upper envelope only; simultaneous attainability of the two perturbed branch inequalities has not been shown.

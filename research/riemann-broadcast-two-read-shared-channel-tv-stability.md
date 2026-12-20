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

## Complete sharp envelope beyond δ=1/9

[Cauchy's matching construction](https://github.com/eliottcassidy2000/math/blob/78b3e6c1e30dc0db2349a86a9891f66289f12a38/research/cauchy-broadcast-star-sharp-pair-marginal-stability.md) closes the first branch 0≤δ≤1/9. The exact maximum for 1/9≤δ≤1/4 is **√δ/2**, followed by the universal cap 1/4 for all larger δ. So the first branch is followed by a perfect-feedback regime and then a plateau.

To prove the new upper bound, retain the notation g for twice the gain and d for the starter contrast. As the adaptive accuracy is at most 1, x+y≤1−d. Fixing either branch gives g≤min(x,y), hence d≤1−2g. The previous upper bound is g≤f(d) with f(d)=(d−d²+2δ)/(1+d). This function is increasing up to d*=√(2−2δ)−1. For 1/9≤δ≤1/4 one has 1−2√δ≤d* (square and use (1−√δ)(1−3√δ)≤0). If g>√δ, then d≤1−2g≤d* and
`g ≤ f(d) ≤ f(1−2g)`.
Clearing the positive denominator yields g²≤δ, a contradiction.

For equality, write r=√δ, s=1−r. Use the one-leaf channels A=(r,s), B=(0,s), C=(r,1), each listed by P(1|root=0),P(1|root=1). Under root 1, C is deterministic. Perturb the conditional A,B product by adding r² to (A=0,B=1) and (A=1,B=0) and subtracting r² from (0,0) and (1,1). This is nonnegative since the subtracted entries are r² and s². Under root 0, B is deterministic and use the reflected edit on A,C with the same amplitude. The two pair TVs in the joint law are r²=δ, and B,C are conditionally independent throughout. Single channels are unchanged.

Read A, then B on 0 or C on 1. All four resulting outcomes identify the root with certainty. For AB and AC one branch is certain and the other has a tie on one outcome; each fixed score is 1−r/2. The fixed BC pair has the same score from the reflected one-sided tests. The advantage is r/2. At δ=1/4 the witness already attains the universal quarter gain, so it also certifies the plateau. For the claimed upper bounds the models need not have full support; adding arbitrarily small independent full-support noise gives approximations to the boundary examples.

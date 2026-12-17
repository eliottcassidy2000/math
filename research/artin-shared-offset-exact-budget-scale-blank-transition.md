# The shared-offset design has a blank-read transition at Bλ=3

The [common-mode saturation and quota formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/82d135fb61fbe272d7353867eec3a377b4521154/research/artin-exact-saturation-with-common-mode-and-blank.md) makes the transition explicit in the two-regressor experiment f(x)=(x,x²). Let B be the number of physical reads and let the common offset variance be λ=γ/B, with γ fixed. Then the optimal variance is V_γ/B+O_γ(B⁻³), with the following exact continuous designs.

* For 0≤γ≤3 there are no blanks in the continuous optimum. The positive sites are x and 1, where x is the unique solution in [√2−1,1/2] of
  `γ=(1+x)(x²+2x−1)/(1−x)³`.
  With g(x)=(1+x)/(1−x), the value is V_γ=(g(x)²+γ)/x². The two positive quotas have ratio 1:x.
* For γ≥3 the positive sites are 1/2 and 1. The fraction of physical blanks is (1−3/γ)/4, and the positive quotas as fractions of B are (1+1/γ)/2 and (1+1/γ)/4. The value is V_γ=64/(1+1/γ).

For fixed γ<3 all sufficiently large exact integer designs have no blanks. At γ=0 the independent-noise constant for these specific regressors is (3+2√2)², not 16: the quota formula at λ=0 gives that value directly.

## Proof

The two positive sites are x and 1 by exact saturation. Their signed total weights are −A and b, where A=1/[x(1−x)] and b=1/(1−x), while c=A−b=1/x. Write z for the fraction of blanks. Conditional on z, minimizing over the other real quotas gives the scaled loss
`(A+b)²/(1−z)+c²/(z+1/γ)`
for γ>0, and gives (A+b)²/(1−z) at γ=0. The formula follows by equal marginal cost for the two positive quotas. Minimizing in z≥0 yields
`z=max(0,(1+1/γ)(1−x)/2−1/γ)`.

On the positive-blank branch, the loss is 4/[x²(1−x)²(1+1/γ)], minimized at x=1/2 if that point is feasible. It is feasible exactly when γ≥3; for these parameters Cauchy–Schwarz gives this same lower bound globally. If 0<γ<3 and there is a positive-blank branch, its x range ends at (γ−1)/(γ+1)<1/2 and its cost decreases to that endpoint. The no-blank objective is (g(x)²+γ)/x². Its derivative has the sign of x g g'−g²−γ, which equals the indicated rational expression minus γ. Below √2−1 the rational expression is negative; above it the factors (1+x), (x²+2x−1) and (1−x)^−3 are positive and strictly increasing. Hence the no-blank objective has exactly the advertised minimum. The two branch derivatives agree at their shared boundary (the z derivative vanishes there), so the no-blank minimum lies strictly above the boundary for γ<3. This also covers γ=0 by direct minimization.

For integer quotas, round the continuous physical quotas at the chosen x while preserving their sum and any zero quota. The linear term cancels on the positive-quota face and the rounded fraction errors are O(B⁻¹). The scaled loss changes by O_γ(B⁻²), giving the displayed variance error. For fixed γ<3, uniqueness and compactness force the exact minimizing x and fractions to approach the continuous optimum. There the derivative in the blank fraction after optimizing the positive split is strictly positive. A blank then raises scaled loss by at least c_γ/B, which cannot beat the rounded no-blank design's O_γ(B⁻²) error.

This is the scalar noise experiment, not a new covariance model for the arithmetic Artin grid.

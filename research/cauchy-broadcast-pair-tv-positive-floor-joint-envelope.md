# A joint transition-floor and pair-TV feedback envelope

Combine the [positive marginal transition floor](https://github.com/eliottcassidy2000/math/blob/5562f953ab016aa76680cfbf2d2d7887c208df32/research/cauchy-broadcast-asymmetric-two-read-noise-floor.md) with the [joint-TV perturbation allowance](https://github.com/eliottcassidy2000/math/blob/9ce12fce17ec495300bbb26de0b1560c15dcb372/research/cauchy-broadcast-star-pair-marginal-stability-all-deltas.md). The reports can be dependent; every single-report probability under each root is at least epsilon, and every joint-with-root pair is at standard TV distance at most δ from the product with these same margins. For 0≤epsilon≤1/4 the exact optimum of two-read feedback over fixed pairs is:

    3/2 − epsilon − sqrt(2−2epsilon−2δ),        0≤δ≤δ₀;
    (epsilon + sqrt(δ−epsilon+epsilon²))/2,    δ₀≤δ≤1/4;
    1/4,                                      δ≥1/4;
    δ₀ = epsilon + (1−4epsilon)(1+2epsilon)/9.

Here a floor is imposed on *single-report* channels, not on conditional pair-table cells. In particular, exact adaptive accuracy can still become one even with every individual channel strictly positive. The first formula also holds for 1/4≤epsilon≤1/2 and 0≤δ≤(1−2epsilon)/2. For 1/4≤epsilon≤1/2, the value stays at (1−2epsilon)/2 for all δ≥(1−2epsilon)/2, completing the high-floor region.

## Two bounds and the first regime

Put b=1−2epsilon, let d be the first report's contrast and t the larger continuation contrast. If either branch has no improvement, the fixed pair can match the adaptive score. Otherwise, the product-law low-answer branch gain is bounded by ((1−y)t−d epsilon)/2 and analogously for the high branch, with x,y the starter's probabilities of 1. The checkerboard deviation adds at most δ/2 per branch. Comparing against either actual fixed continuation and the stronger singleton therefore gives

    G ≤ (1−d)t/4−d epsilon/2+δ/2,
    G ≤ d(b−t)/2+δ.

Taking the same positive weighted combination as in the no-floor case bounds G by [d(b−d)/2+δ]/(1+d). Its maximum is at d=sqrt(2−2epsilon−2δ)−1 in the stated first regime; the two bounds meet at t=b−d. Set s=(1+d)/2 and choose the symmetric starter and reflected B=(epsilon,epsilon+t), C=(1−epsilon−t,1−epsilon).

Under root 0, lower P(A=0,B=1) by λ0; under root 1, raise it by λ1. Apply the reflected changes to A,C under opposite roots. The selected branch gains δ/2 when λ0+λ1=δ, and the unused branch becomes an exact posterior tie, since st−d(1−epsilon)=δ. The maximum feasible edits in these two tables are λ0≤s epsilon and λ1≤(1−s)(epsilon+d). Their sum is epsilon+d(1−d)/2. The condition δ≤that sum is exactly d≥(1−4epsilon)/3, explaining δ₀ when epsilon≤1/4. When epsilon≥1/4 it is automatic throughout the stated nonnegative-d range.

For simultaneous realization, make B,C conditionally independent given (R,A). Their marginal table conditional on either root differs from their original product by a checkerboard of magnitude λ0λ1/[s(1−s)], with the same sign and value for both roots by reflection. Thus the BC likelihood difference and fixed accuracy are unchanged. Its joint TV is 2λ0λ1/[s(1−s)]≤λ0+λ1: if u=λ0/s and v=λ1/(1−s), then u,v≤1/2 and 2uv≤min(u,v)≤su+(1−s)v. The inequality v≤1/2 follows from epsilon+d≤epsilon+sqrt(2−2epsilon)−1≤1/2. The first-regime upper bound is therefore attained.

## Perfect-adaptive middle regime

Write g=(epsilon+sqrt(δ−epsilon+epsilon²))/2 so δ=epsilon(1−4g)+4g² and g≥(1+2epsilon)/6. In addition to the two branch bounds, G≤(1−t)/2 by the unit accuracy cap. If G>g, then t≤1−2g and eliminating d by the second branch bound gives

    G < t/4+δ/2 − (g−δ)(t+2epsilon)/(2(b−t)).

Away from the endpoint, b−t≥2(g−epsilon)>0 and g−δ=(1−4g)(g−epsilon)>0. The right side is increasing for t≤1−2g: its derivative is at least 1/4−(g−δ)/[8(g−epsilon)²]≥0. At the boundary its value is g. The endpoints follow from the adjoining cases or continuity.

For attainment set s=1−2g, t=s, keep the same reflected channel form, and use λ0=s epsilon and λ1=(1−s)(1−epsilon−s). Their sum is δ. The selected branch now has no wrong-decision mass; the unused branch is an exact tie. BC keeps singleton accuracy (1+s)/2 by the conditional coupling calculation above, so the gap is g. The floors hold since 1/2≤s≤(2−2epsilon)/3≤b. At δ=1/4 take s=1/2, and retain that witness above the threshold. The universal 1/4 cap follows by fixing the more valuable observed branch as in the no-floor proof.

## High-floor plateau

In fact the singleton contrast cap b gives a universal gap bound b/2, without any pair-TV assumption. To see this, consider the continuation B used on A=0. If its gain on that branch is g_0>0, name the output that flips the decision toward root 1 by “1.” The signed root-conditional likelihood excess at (A=0,B=1) is 2g_0. The total signed excess at B=1 is at most b by the floor, so at (A=1,B=1) the excess is at most b−2g_0. Thus reading B on A=1 would improve its accuracy by at least max(0,g_0−b/2). Reflecting the argument for C, its unused-branch improvement is at least max(0,g_1−b/2). The fixed pairs AB and AC can use both of their own branches. Consequently G≤g_1−g_0+b/2 and G≤g_0−g_1+b/2, so G≤b/2. For epsilon≥1/4 the first-regime witness attains exactly b/2 at δ=b/2 (with d=0), and the same witness remains admissible for every higher budget.

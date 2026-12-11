# A centered exponential rook correction sharply lowers the next Hamilton proxy error

2026-12-11. Gauss's [all-order polynomial correction](gauss_hamilton_rook_all_order_gap_corrections_20261211.md) gives the right order. Keeping the same first measured gap statistic, an exponential proxy and a deterministic degree centering substantially reduce the exact next constant. No new mask reads are used.

Use M=m+1, u=1/M, r=1−u and Gauss's weighted rook proxy V. On a legal k-coupon monomial with empty-slot gaps g_j, its true coefficient ratio is

    R = r^(−k(k−1)/2) ∏_j [ (1−j u)/r^j ]^(g_j).

Put K=k(k−1)/2 and F=Σ j(j−1)u g_j. The centered exponential proxy multiplies the old coefficient by

    R_c = exp[ −K log r − (u/2) F − (u²/6) Σ_(j=1)^k (j²−1) ].

As usual one may discard degrees k>floor(log M), keeping the constant term. This bounded-order cutoff has error smaller than every fixed inverse power. If Z denotes the true first-contact factor, the new limit is

    M⁴ E[(Z−V_c)²] → exp(1/2) · 539/8640.

Dropping the deterministic last term but still exponentiating the first gap correction gives exp(1/2)·8689/51840. The centering is optimal among corrections that only add a deterministic order-u² term depending on k to this exponential proxy. In particular the two constants concern the same measured first gap statistic, in contrast to adding a fresh second gap moment.

## Why the centering works

The log ratio is

    log R = −K log r − Σ_(n≥2) (u^n/n) Σ_j (j^n−j)g_j.

After keeping n=2, divide the omitted log error by u². Under squared rook coefficient weights at fixed k the variables u g_j converge to independent E_j of exponential rates 2j (Gauss's gap law). The new first omitted term is −(1/3)Σ (j³−j)E_j. Its mean is −(1/6)Σ(j²−1), the deterministic shift used above, and its variance is (1/36)Σ(j²−1)². At fixed k both logs tend to zero and the coefficient error has the same scaled limit as the log error. The squared rook coefficients weighted by degree tend to 2^(−k)/k!. Thus divide out exp(1/2) and average the conditional variance over K₀~Poisson(1/2). The polynomial Σ_(j≤k)(j²−1)² has initial forward differences (0,0,9,46,60,24), so its average divided by 36 is 539/8640. Adding the squared uncentered mean produces 8689/51840 (the forward differences of the combined polynomial are (0,0,18,140,306,264,80)). The minimality assertion is ordinary conditional least squares at a fixed k.

For uniformity, through k≤floor(log M) the positive parts of both corrected and exact logs are at most −K log r=O(uk²), because all gap terms and the deterministic shift are nonpositive. The logarithmic Taylor remainder divided by u² is bounded by a fixed polynomial in k times 1+u max_i t_i under the gap notation of Gauss. The geometric square-coefficient time weights give polynomial uniform moments of the latter; hence the factorial degree weights dominate and yield uniform integrability. The same estimates control differences after exponentiating by the mean value inequality. Above the cutoff all proxy terms were discarded and the true square coefficients have a factorial tail, negligible even after scaling M⁴. This proves the stated sharp limits.

An optional improvement uses still only the same statistic F: instead of a fixed mean, regress the variable −(1/3)Σ(j³−j)E_j on Σ j(j−1)E_j at each k, adding that affine prediction times u² in the exponent. The residual variance is then

     (1/36)[Σ(j²−1)² − (Σ(j−1)(j²−1))²/Σ(j−1)²],

interpreted as zero if the denominator is zero. This follows from the independent exponential variances 1/(4j²). The expression vanishes at k=2 and is strictly smaller than the centered coefficient for k≥2. The same limit proof applies: the regression slope is nonpositive and its intercept has polynomial k-growth, so the upper logs and factorial domination remain controlled. No claim is made of optimality over nonlinear functions of the first gap statistic or other proxy classes.

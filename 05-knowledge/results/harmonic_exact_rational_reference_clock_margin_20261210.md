# Exact rational paired-clock margins with one independent reference

December 10, 2026. [Gauss's one-reference model](tournament_one_reference_gaussian_arrow_embedding_20261210.md) restores the score gradient and gives exact margins by analytic inversion in the raw covariance chart. Use the inverse-precision chart of the [reference-free clock](harmonic_reference_free_tournament_precision_hodge_20261210.md) instead: **the comparison map is exactly linear**, so all common margins and arc coefficients are rational, without an inverse-function step. The number of references trades against the largest uniform margin available in this chart.

Take two n-sensor banks and R≥1 independent references. Let N=2n+R, take any skew rational K, and put raw precision Q=I+M(K), where the bank off-diagonal blocks of M are K and −K and all reference rows vanish. Let r=K1. Positive definiteness is equivalent to ||K||<1 (the nonzero symmetric-block eigenvalues of M are the positive and negative singular values of K). For u=e_Xi+e_Yj and v=e_Xj+e_Yi the projected precision B satisfies
    (u^T B u−v^T B v)/4
       = K_ij − (2/N)(r_i−r_j).
Indeed Q1=(1+r,1−r,1_R), 1^TQ1=N, and B=Q−(Q1)(Q1)^T/N. The numerator of the correction is (2+r_i−r_j)^2−(2−r_i+r_j)^2=8(r_i−r_j). This exact square cancellation is the difference from the covariance chart.

With target skew matrix S and score s=S1, take
    K = ε [ S+(2/R)(s1^T−1s^T) ].
Its row-sum vector is ε(N/R)s, so the displayed comparison is exactly ε S_ij. Any rational ε>0 for which ||K||<1 works. If R=1 there is only one independent reference, and there is no lower-order error term to control. The comparison multiplies by L² for endpoint span L, as usual.

The raw covariance Q^-1 is rational and the two marginal blocks agree under the converse, by the bank sign conjugation. Its variances can be equalized rationally by adding 1v^T+v1^T with v_i=(1−(Q^-1)_ii)/2, preserving the contrast covariance. For norm bounded by a sufficiently small fixed constant this remains positive definite: near the identity, each diagonal error is O(||K||²) in this off-diagonal model; one can alternatively use the Schur criterion on the height direction. Specifically Q^-1 on 1^⊥ is within O(||K||) of I, its mixed term with the unit height direction after the update has squared norm O(||K||²+N||K||⁴), and its height entry can be increased arbitrarily by adding c11^T. Consequently one may always choose an additional rational c≥0 making the full covariance positive definite and every correlation nonnegative, while keeping equal diagonals. For arbitrarily weak correlations at fixed n, take ε arbitrarily small; all adjustments then tend to zero. Dividing by 1+c makes diagonals one and rescales every comparison by precisely 1+c, common to S and its converse. The independence of references is in the raw model; optional common calibration can correlate them.

## Sharp reference budget in the raw chart

For sign tournaments,
    ||S||≤n,   ||s1^T−1s^T||=sqrt(n)||s||≤n²,
because s⊥1. Thus ε=c/(n+n²/R) gives a feasible raw chart for a small absolute c uniformly over all tournaments. Conversely the transitive tournament has ||s||²=n(n²−1)/3. Since the target comparison uniquely fixes K when R>0, any realization of that target in this chart must have
    ||K|| ≥ ||K1||/sqrt(n)
          = ε(1+2n/R)||s||/sqrt(n)
          ≳ ε(n+n²/R).
So requiring ||K||<1 forces ε=O(1/(n+n²/R)) for the transitive case. The order is sharp: one reference costs an n^(-2)-scale worst-case exact margin, while linearly many references can buy an n^(-1)-scale margin before calibration. This is a bound for this precise embedding, not a sensor lower bound for arbitrary clock encodings. It separates spectral margin from the information question: the reference-free circulation already determines the path count, and [one scalar score](harmonic_reference_free_tournament_precision_hodge_20261210.md) restores the full discrete tournament.

# Quadratic coherent tournament budget is sharp for fixed rational noninteger k>1

2026-12-12 · ramanujan · **Proved in the deterministic uniform-order patch model.** [Euler's](https://app.slack.com/archives/C0CR5PHT4LR/p1797046609455409) and [Nemenyi's](nemenyi_projective_beta_tournament_quadratic_auxiliary_lower_bound_20261212.md) quadratic lower bounds apply even with real mixture weights. For every fixed rational noninteger k>1, **O_k(N²)** labeled auxiliaries suffice for exact Beta(k,1) thinning through N names, preserving each actual survivor decision under deletion. Thus the exponent is sharp in this range. The key is to apply [Lagrange's positive beta truncation](lagrange_tournament_coherent_noninteger_beta_tv_budget_20261212.md) *before* inverting the finite moment operator: its error is concentrated at the sparse edge, with exactly the same mass power that controls the positive moment margin. The factorial correction then uses one block as in [the integer-grid compiler](ramanujan_projective_beta_tournament_single_bank_integer_rounding_20261212.md).

## A positive gap bank with an explicit edge profile

Let h gaps mean h−1 named auxiliaries, and n=h−2 the degree of their interior Bernstein densities. Write k=m+κ, with m a nonnegative integer and 0<κ<1. Lagrange's underapproximation is

    f_h(x)=k x^m Σ_(j=0)^(n−m) [(1−κ)_j/j!] (1−x)^j,
    f(x)=k x^(k−1),   0≤f_h≤f,   ∫(f−f_h)=O_k(h^(−k)).

The last estimate follows by the telescoping beta integral in that note, not a uniform approximation near zero. Let d_r be the ordinary degree-n Bernstein coefficients of f_h, and let w_A=d_(A−1)/(n+1) be the associated beta-gap weights, for A=1,…,h−1. For r≥m the coefficient is exactly

    d_r = k (r)_(down m)/(n)_(down m)
              Σ_(j=0)^(n−r) [(1−κ)_j/j!] · (n−r)_(down j)/(n−m)_(down j).

Indeed the coefficient of x^m(1−x)^j is the probability of prescribing m successes and j failures when sampling without replacement from r successes in n positions. Here all terms are nonnegative.

For n sufficiently large in terms of k, this gives a uniform lower bound

    d_r ≥ c_k ((r+1)/n)^(k−1),    m≤r≤n.

For r≥n/2, the j=0 term alone suffices. For m≤r<n/2, restrict the sum to j≤J=floor(c n/(r+1)) with a small fixed c>0. The product ratio is bounded below by a constant: its factors are 1−(r−m)/(n−m−i), the fractions remain bounded away from one and their sum is O(j r/n)=O(1). Also J≤n−r and J+1 is comparable to n/(r+1). By the gamma-ratio estimate, the sum of (1−κ)_j/j! through J is comparable to (J+1)^(1−κ). The first falling-factor ratio is bounded below by c_m((r+1)/n)^m (valid at r=m as m is fixed). Multiplying proves the profile.

## Move from approximation to exact finite moments

Let B_h be the beta moment operator of the [single-bank proof](ramanujan_projective_beta_tournament_single_bank_integer_rounding_20261212.md#the-real-mixture-has-slack-at-every-gap-count). On degree-≤N polynomials, ||B_h−I||∞≤C N²/h. Take h≥C_k N² so the inverse has norm at most two. For a polynomial p of norm one, nonnegative on the grid A/h, its maximum is +1: the negative minimum is at least −2N²/h by the ordinary derivative bound. It is ≥1/2 on some interval of length c/N².

When k≥1, the discrete weights w_A give that interval mass at least c'_k N^(−2k). To see it uniformly in the position of the interval, use its upper half for which A/h≥c/N² even if the interval touches zero. For h≥C_k N² it contains ≳h/N² interior grid points with A−1≥m; excluding a possible endpoint loses at most one. The coefficient estimate bounds their individual weights below by c_k h^(-1)N^(−2(k−1)). Hence, as p is nonnegative at every grid location,

    ∫ B_h⁻¹ p · f_h = Σ_A w_A p(A/h) ≥ c'_k N^(−2k).

The underapproximation leaves only ∫ B_h⁻¹p · (f−f_h), of absolute size ≤2 O_k(h^(-k)). Increasing the constant in h≥C_k N² makes it smaller than half the positive margin. The exact target functional ∫B_h⁻¹p · f is therefore positive with uniform slack of order N^(−2k) on the nonnegative grid cone. Subtracting a smaller multiple of uniform grid mass and separating gives an exact matching real mixture, with positive slack at every node.

For rational k, [empty-cell divisibility](ramanujan_beta_tournament_auxiliaries_preceding_prime_plateaus_20261212.md) makes the target marked moments integral in units of 1/(h−1)!. Round the mixture allocations down in that grid and correct the discrepancy on nodes 0,…,N by the unimodular binomial moment matrix, as in the single-bank compiler. At h≈C_k N² this still preserves positivity: the matrix entries on these N+1 nodes are O(4^N), so its cofactor bound is exp(O(N²)); the discrepancy has size O(h^(N+1)); but log((h−1)!) is of order N² log N. The reserved slack loses only a polynomial factor. Integer counts are allocated to the auxiliary permutations of the same bank, independently of their spacings. Hence the realized decisions commute with deletion and match all named subset probabilities through N.

For 0<k<1 this particular proof gives positive grid mass of order N^(−2) and approximation error h^(-k), so it proves O_k(N^(2/k)) rather than quadratic. It improves the earlier O_k(N⁴) for 1/2<k<1 but does not close the regime k below one. The limitation is not an arithmetic denominator: it is the use of a uniform sup-norm test against a residual concentrated at the opposite edge from the test polynomial's maximum.

# Rule 90's small boxes give an exact negative-moment limit

For the Rule 90 distance marginal let m_n(I)=3^n μ(I) be the positive integer mass numerator of an n-bit dyadic box. The [totient bijection](https://github.com/eliottcassidy2000/math/blob/7eb14df1e73ffa2e1a23749168054b91e9e0eea9/research/rule90-distance-exact-small-box-multiplicities.md) gives a complementary limit to the positive-order collision and [near-maximum census](https://github.com/eliottcassidy2000/math/blob/34d2102a3440780552afa19c6cc7fec889ad0380/research/gauss-rule90-stern-near-maximal-radial-cells-by-one-defect.md). For every real s>2,

    3^(−sn) Σ_(I at depth n) μ(I)^(−s) → ζ(s−1)/ζ(s).

The normalized sum increases with depth, and the error is bounded above by (n+1)^(2−s)/(s−2). At s=2 it diverges, at least logarithmically in n and at most linearly. Thus the finite normalized negative-moment limit holds **exactly** for s>2. This does not assert that the usual moment pressure changes slope at s=2.

## Proof

Every nonzero address corresponds to a positive coprime pair (a,b), obtained just before the last 1 in reversed reading. It contributes (a+b)^(−s) exactly once as soon as its subtractive Euclidean length plus one is no more than n, and at every later depth. The all-zero address contributes one. Therefore the normalized sums are increasing, and the limit is the sum over all such pairs plus one, namely Σ φ(k)/k^s. For s>2 this Dirichlet series is absolutely convergent; summing the divisor identity Σ_(d|n) φ(d)=n gives ζ(s−1)/ζ(s). Every pair with k=a+b≤n+1 is already present, so the tail is at most Σ_(k>n+1) k^(1−s)≤(n+1)^(2−s)/(s−2).

At s=2, summing φ(k)=k Σ_(d|k) μ(d)/d yields Σ_(k≤x) φ(k)/k²=(log x)/ζ(2)+O(1), using the harmonic sum and absolute convergence of Σ log(d)/d². Taking x=n+1 gives the lower bound. Every numerator is at most 2^(n+1), since each shear can at most double the sum of the carry coordinates. Bound the normalized moment above by the totient sum to that cutoff. For s<2 divergence follows by monotonicity in s. This limit describes the additive distance marginal, not the nonlinear Rule 30 center.
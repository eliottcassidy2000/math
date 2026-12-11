# The polarized outer mark has a uniform archimedean height law

For the [marked Lagrangian outer-depth states](kaczynski_absolute_shtuka_symplectic_depth_collapse_all_ranks_20261211.md) over Z/p^k, keep one actual integral chart as follows. Let U be uniform among free Lagrangian summands of (Z/p^k)^(2r) and use the preimage Λ_U={v∈Z^(2r):v mod p^k∈U}. Its determinant is p^(kr). The normalized lattice p^(−k/2)Λ_U has covolume one and retains the unimodular integral symplectic pairing. Uniformly in p,k and 0<ε≤1,
  P(λ₁(Λ_U)≤ε p^(k/2)) ≤ C_r ε^(2r).
In particular a high probability fraction of marks require the natural square-root depth in the **same** fixed archimedean coordinates, rather than escaping through changing the chart. This is a statement about a split toy model, not an arithmetic height upper bound for a global shtuka.

For a primitive vector modulo p^j, transitivity gives its probability of containment in a uniform Lagrangian as the ratio of primitive counts
 (p^(jr)−p^((j−1)r))/(p^(2jr)−p^(2(j−1)r))
 = p^(−(j−1)r)/(p^r+1).
For an integral v=p^a w with w primitive at p, a<k, its test reduces to the one at depth j=k−a, by freeness of the summand/complement and uniform reduction. If R≤p^(k/2), then a nonzero v in the ball of radius R cannot be divisible by p^k. The number of w in the ball of radius R/p^a is O_r((R/p^a)^(2r)) when the latter radius is at least 1, and zero otherwise. The union bound is therefore O_r(R^(2r)p^(−kr) Σ_{a≥0}p^(−ra)), proving the assertion. Deterministically λ₁≪_r p^(k/2) by Minkowski, so this is the right scale. For a fixed confidence level all successive minima are comparable on the same event, by Minkowski's second theorem and the lower bound for the first minimum.

## Rank two: exact count at every depth, and a p-independent limit

Suppose r=1 and 1≤R<p^(k/2). Each rational line admitting a vector of Λ_U in this ball can be written uniquely as the span of a primitive integer vector w modulo sign. Any multiple n w that works can have its prime-to-p factor removed without spoiling the congruence. Thus the line contributes precisely when p^a w∈Λ_U for a=floor(log_p(R/||w||)), and its probability is p^(a+1−k)/(p+1). Two distinct rational lines cannot both contribute: the determinant of any two admitted vectors is divisible by p^k and has absolute value ≤R²<p^k. Consequently
  P(λ₁≤R) = [p^(1−k)/(p+1)] Σ_(w primitive mod sign,||w||≤R) p^floor(log_p(R/||w||)).
In particular, with R=ε p^(k/2) and any fixed 0<ε<1, this tends to 3ε²/π as p^k→∞, with no fixed-prime restriction.

For the last assertion put N(t)=#{primitive w mod sign:||w||≤t}. Elementary disk counting and Möbius inversion give N(t)=(3/π)t²+O(t log(2t)) for t≥1. Summation by parts of the geometric jumps of the summand gives exactly
 N(R)+Σ_(j≥1)(p^j−p^(j−1))N(R/p^j).
The leading term of this sum is (3/π)R²(1+1/p), since 1+(1−1/p)Σ_(j≥1)p^(−j)=1+1/p; cutting the geometric sum where R/p^j<1 creates O(R) error. The disk error sums to O(R log²(2R)), uniformly in p. Multiplying by the prefactor cancels 1+1/p exactly and yields the claimed limit, with error O(p^(−k)R log²(2R)). Thus the uniform-level result continues to hold across a growing p-adic clock, rather than just the prime-level phase census.

# The marked log-log threshold for every fixed low representation count

This extends Euler's missing-site log-log threshold in the independent sampling model related to [Erdős #66](https://www.erdosproblems.com/66). It does not resolve the deterministic problem. Include j independently with probability

    p_j = sqrt[(2/π)(log j+a log log j+b)/j]

for all sufficiently large j; make any finite edits to the probability rule if necessary. Let U_n count representations n=i+j with i<j, both sampled. Fix an integer R≥0. Then almost surely U_n≥R+1 eventually exactly when a>R+1. At a=R+1, on the translated log log n axis, the sites with U_n=R converge to a homogeneous Poisson process of intensity 4 exp(−b)/R!. Sites with fewer than R occur only finitely often almost surely. In addition, each limiting point carries R independent smaller-summand marks u=i/n with the folded arcsine density

    dν(u) = 2 du / (π sqrt(u(1−u))),  0<u<1/2.

The marks are unordered within a point, and independent across the limiting points. R=0 gives Euler's zero-site case. These statements also hold for the ordered representation function after replacing the fixed level R by 2R: the central term changes at most finitely many sites with U_n≤R almost surely for all fixed a,b.

## Simultaneous low counts, even at far-separated sums

For finitely many distinct sums n_i, partition their matching edges into a fixed finite collection of colors indexed by sum and by smaller-endpoint fraction. Let X_j count represented edges of color j, λ_j be its expectation, and Λ=Σ λ_j. Allow as colors any fixed partition of (0,1/2) into intervals of positive length, including those touching an endpoint.

For an edge uv its event probability q=p_up_v is uniformly small as min n_i→∞. The sum of q² is o(1): in one matching at least one endpoint is ≥n_i/2, so max q=O(sqrt(log n_i/n_i)), while the sum of q is O(log n_i). The wedge sum for overlapping edges of sums n≤m is O(log^(5/2) n/sqrt(n)), uniformly in m. Write the common endpoint h. If h≤n/2, the two other endpoints are ≥n/2 and m/2 and the estimate follows by Σ_{h≤n/2}p_h=O(sqrt(n log n)). If h>n/2, bound p_h by O(sqrt(log n/n)) and sum p_{n−h}p_{m−h} using an eventually decreasing envelope O(sqrt(log(2+j)/(1+j))) and its squared sum O(log² n). Edges within one matching do not overlap. These estimates also apply after restricting to a color.

For real 0≤z_j≤1, independently give every edge of color j a live mark with probability 1−z_j. The joint pgf E∏z_j^(X_j) is the probability of no live represented edge. In the product space of sites and marks, Harris's inequality gives the product lower bound and [Janson's inequality](https://arxiv.org/abs/1406.1248) gives the exponential upper bound. The estimated square and wedge sums imply, uniformly in these real z_j,
```
    E ∏ z_j^(X_j) = exp(−Λ + Σ λ_j z_j + o(1)).
```
This real-parameter argument suffices for sharp relative point counts. Put z_j=w_j/λ_j and multiply by exp(Λ). The resulting entire polynomials have nonnegative coefficients, so their supremum over each fixed complex polydisk is bounded by the value at the positive radius vector. They converge on real positive boxes to exp(Σw_j), and the identity theorem in each variable and compactness give locally uniform complex convergence. Cauchy coefficients then yield, uniformly as min n_i→∞ for any fixed nonnegative integers r_j,
```
 P(X_j=r_j for all j) = (1+o(1)) exp(−Λ) ∏ λ_j^r_j/r_j!.
```
For uniformity, apply the same normal-family argument to any sequence of arrays of sums violating it. This avoids using an absolute Poisson approximation on exponentially rare events.

## Log-log axis and geometric marks

The unconditional mean of U_n is log n+a log log n+b−2 log 2+o(1). In a relative interval I of smaller summand fractions its leading mean is ν(I) log n. For the constant term in the full mean, expand the product of square roots about log n+a log log n+b. The first-order correction is the integral of (log u+log(1−u))/2 against ν, equal to −2 log 2 by the Beta(1/2,1/2) logarithmic moment. Justify expansion first for u≥(log n)^−4, where its square error is O((log log n)^2/log n); the smaller endpoint contributes O(1/log n) by the square-root envelope. The Riemann-sum error on the truncated interval vanishes, and truncated logarithmic-moment tails vanish as well. A finite probability edit contributes only O(sqrt(log n/n)).

With one fixed count, the point probability is (4e^(−b)/R!+o(1))/(n(log n)^(a−R)). The sum of this probability converges iff a>R+1. For divergence, the two-sum estimate yields relative asymptotic independence uniformly on the tail; the second moment applied arbitrarily far out gives infinitely many occurrences almost surely. Convergence for all lower levels follows by summation. With a=R+1, sums of the discrete measure 1/(n log n) over translated bounded intervals of log log n converge to their lengths. Factorial moments with the simultaneous point-count lemma prove the Poisson limit; splitting into endpoint-fraction colors makes the mark distribution the multinomial law of R iid ν samples. Refining the color intervals gives the marked statement. Finally the diagonal Bernoulli at n/2 is independent of U_n and its success probability is O(sqrt(log n/n)); the expected number of times it changes a site with U_n≤R is finite.

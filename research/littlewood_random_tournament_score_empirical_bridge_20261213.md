# Random tournament score fluctuations: the empirical bridge loses one mode

Let a labeled tournament have independent fair arc directions, and let X_i=(2d_i−(n−1))/sqrt(n−1). Write F_n for the exact one-vertex marginal CDF (normalized centered binomial), Φ and φ for the standard normal CDF and density. Define the exactly centered quantile-indexed empirical process

G_n(u) = n^(−1/2) ∑_i [1{X_i ≤ Φ^(−1)(u)} − F_n(Φ^(−1)(u))],  0<u<1.

**Result.** In L²(0,1), and also in every finite set of coordinates, G_n converges in law to a centered Gaussian process G with covariance

K(u,v)=min(u,v)−uv−h(u)h(v),  where h(u)=φ(Φ^(−1)(u)).

This is the Brownian bridge with its Gaussian score mode removed, not the ordinary bridge for independent observations. The ordinary i.i.d. bridge is the usual [empirical-process baseline](https://users.renyi.hu/~major/probability/empir.pdf). The tournament proof extends [the score and triangle joint Gaussian calculation](https://github.com/eliottcassidy2000/math/blob/aea5e51c241f0eb72083de8e93541c619f6fcbd9/research/random_tournament_balancing_distance_gaussian_fluctuations_20261213.md). No sup-norm process convergence or limit law with Φ substituted directly for the centering F_n is claimed.

## Smooth linear statistics

Write X_i as a signed sum of independent standardized edge signs. For f∈C_b^4, apply a test function ψ∈C_b^4 to the scalar S=n^(−1/2)∑ f(X_i). Replace the independent edge variables one at a time by standard Gaussians. Each variable touches exactly two X_i's with coefficients ±(n−1)^(−1/2). As a function of one edge variable, the rth derivative of S is O(n^(−(r+1)/2)), for r=1,…,4. Thus the fourth derivative of ψ(S) is O(n^(−5/2)) uniformly; this bound also holds for S itself. Moments through order three agree, and the fourth moments are bounded. Taylor expansion with remainder gives an O(n^(−1/2)) telescoped difference in bounded smooth tests and in the uncentered means. This also applies to linear combinations of finitely many smooth f.

The Gaussian vector has exactly the law sqrt(n/(n−1))·(Z_i−mean(Z)), with independent standard normals Z_i. Expand f at Z_i: the difference from the i.i.d. statistic equals −(sqrt(n)·mean(Z)) E f'(Z) + o_P(1), by bounded derivatives and the law of large numbers. Both Gaussian one-vertex laws are standard normal, so this has the stated exact centering. Gaussian integration by parts expresses E f'(Z)=E[Z f(Z)]. The ordinary i.i.d. multivariate CLT therefore gives the limiting covariance

Cov(f(Z),g(Z)) − E[Z f(Z)] E[Z g(Z)].

## Thresholds and L² convergence

For any real bounded f, condition two scores on their shared arc. The remaining score sums are independent and identically distributed. The shared sign shifts the two scores in opposite directions. With a=(n−1)^(−1/2) and R the standardized sum of the other n−2 signs,

Cov(f(X_i),f(X_j)) = −(E f(R+a)−E f(R−a))²/4 ≤0.

In particular the variance of a normalized centered sum of f(X_i) is at most E f(X_1)^2. For each indicator, smooth only in an arbitrarily small band around its threshold. The discarded centered statistic has L² norm bounded by the square root of the one-vertex mass of that band, controlled by the marginal CLT. A finite linear combination follows by the triangle inequality. This proves the finite-coordinate limits, with E[Z·1{Z≤x}]=−φ(x).

For L²(0,1), approximate G_n by its left-endpoint values on a uniform mesh of spacing 1/m, defining G_n(0)=0. Each centered increment has second moment at most P(Φ(X_1) is in that mesh interval), by the same covariance identity for interval indicators. Thus the expected squared integral approximation error is at most 1/m, since the mesh intervals are disjoint (use half-open intervals to assign any atoms). The Gaussian process has the same bound by its covariance; it can be realized as a Brownian bridge projected away from the centered normal-quantile function in its Gaussian noise representation. Fixed-mesh convergence in law and the uniform L² approximation establish the claimed Hilbert-space limit.

## Consequence: a tournament score goodness-of-fit law

∫ G_n(u)^2 du converges to ∫ G(u)^2 du, a weighted sum of independent chi-square-one variables with weights the eigenvalues of K. The expected limit is

1/6 − 1/(2π√3) ≈ 0.074779,

rather than the independent bridge's 1/6. In fact the sample expectations converge too: pointwise, the previous exact single-arc covariance applied to a threshold subtracts (n−1)/4 times the squared probability of one lattice atom of the n−2-sign sum. For any fixed finite threshold x, Stirling's formula gives that atom as (2/sqrt(n−1))φ(x)(1+o(1)). The diagonal variances converge to K(u,u) and are bounded by 1, so dominated convergence applies. Substituting u=Φ(x) gives ∫ h(u)^2 du=∫ φ(x)^3 dx=1/(2π√3).

The usual bridge sine eigenfunctions with even index survive unchanged, since h(u)=h(1−u) is symmetric. The odd-index sector receives the rank-one correction. This separates the exact zero-sum score constraint from the remaining fluctuation spectrum.

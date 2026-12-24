# Exponent partition: unbiased boundary Rayleigh law and all clipped basin-power averages

2026-12-24. Derives statistics of subsequential limiting exponent partitions from the [pinned Plasma late two-exponent proposition and strict-order argument](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/short_intervals.tex#L1360-L1610). The comparison requires the source's octave-uniform integer sampling and s/b -> alpha>0 (including infinity). Write A=min(alpha,1/gamma)>0 and V(t)=erfc(t/sqrt(A)). We use the two-exponent law as established in that pinned source.

## 1. Locally finite interval partitions, without full-law stationarity

For each finite rational grid, choose integer exponents h_i with h_i/sqrt(b) -> grid points. By diagonal compactness of finite equivalence relations, any sequence of b has a subsequence on which joint equivalence laws converge on every rational finite grid. The limit is a consistent random equivalence relation on the rationals. Its classes are convex almost surely: strict order of differing adjusted counts holds on finite grids before cutoff, and the source's no-late-coalescence estimate transfers the finite equality relations to later dates. Then equal endpoints force every intermediate grid class to agree. The countable intersection over grids gives rational convexity.

For rational endpoints x<y the coalescence probability tends to V(y-x). For nested dyadic grids in [a,b] with rational endpoints, the number of class boundaries represented between consecutive samples is nondecreasing as the mesh is refined. On an n-subinterval equal mesh its expected value is exactly n[1-V((b-a)/n)]. Therefore monotone convergence bounds the limiting number of rationally visible boundaries by a finite random variable with mean

    lambda*(b-a),   lambda=2/sqrt(pi A).

Each convex rational class now extends to an interval of the real line; an isolated singleton rational class would create coincident boundaries, but the probability of any boundary at any prescribed rational or real location is zero, by the probability of differing rational points in shrinking neighborhoods. In a bounded interval there cannot be two different rationally visible boundaries at the same point unless a singleton rational class lies there. Hence these form a locally finite simple boundary process. No unbounded classes persist because V(t)->0. The void probability on every real interval of length t is V(t), by continuity and rational approximation. The argument identifies intensity but does NOT assume stationarity or uniqueness of the entire limiting point process.

## 2. Boundary-sampled lengths

For a point p of the boundary process, let G(p)>0 be the distance to its next point on the right. Fix any bounded interval I=[a,b] and t>=0. For epsilon>0 consider

    Z_epsilon = (1/epsilon) integral_a^b
       1{ at least one point in (x,x+epsilon],
          no point in (x+epsilon,x+epsilon+t] } dx.

By subtraction of void events,

    E Z_epsilon = (b-a)(V(t)-V(t+epsilon))/epsilon.

Local finiteness and absence of deterministic endpoint atoms imply Z_epsilon converges pathwise to the count of p in I with G(p)>t (for exact gap t the following point lies in the tested interval except on a zero-length set). It is dominated by the count of points in [a,b+1] for epsilon<=1, which has finite mean. Therefore

    E count{p in I:G(p)>t}
       = -(b-a)V'(t)
       = lambda*(b-a)*exp(-t²/A).

This is the exact Campbell intensity law for a single forward gap mark, without requiring that the full boundary process is stationary. Sampling by expected boundary count gives Rayleigh length with survival exp(-t²/A), mean sqrt(pi A)/2=1/lambda, and pth moment A^(p/2) Gamma(1+p/2). The length-biased version has density 4t² exp(-t²/A)/(sqrt(pi) A^(3/2)), precisely the chi_3 law scaled by sqrt(A/2) obtained from the two-sided tagged-anchor calculation. A typical spatial anchor and a typical boundary are distinct sampling rules.

## 3. All basin-power averages on a finite window

Let C_i be the limiting convex classes and l_i=length(C_i intersect [0,L]). For any real p>1, pathwise,

    sum_i l_i^p = p(p-1) integral_(0<=x<y<=L) (y-x)^(p-2)
                 1{x,y in same class} dx dy.

Indeed on one interval of length l the integral is l^p/[p(p-1)]. Taking expectations and using the two-point law,

    E sum_i l_i^p
      = p(p-1) integral_0^L (L-t)t^(p-2) erfc(t/sqrt(A)) dt.

In particular the expected clipped squared basin mass is 2 integral_0^L (L-t)V(t)dt, not simply the square of a mean class width. As L grows, integrating the Gaussian tail by Fubini gives

    E sum_i l_i^p
      = [p A^((p-1)/2) Gamma(p/2)/sqrt(pi)] L
        - [(p-1) A^(p/2) Gamma((p+1)/2)/sqrt(pi)] + o(1).

At p=2 this is 2L sqrt(A/pi) - A/2 + o(1). The leading coefficient equals lambda times the boundary-sampled pth moment; the constant is a genuine clipping effect at both endpoints. All these moments are forced by two-point void data because the classes are intervals. Correlations of two distinct neighboring gaps, variance of the number of classes, and multi-interval void probabilities are not determined by this calculation.

The finite-grid limits above do not assert uniform integrability of the number of classes on the full moving b-grid; microscopic classes may require separate bounds. The formulas are for every subsequential limiting interval partition, whose one-gap intensity and clipped mass moments are the same even if full uniqueness is unknown.

Archive lenses: [October first-entry basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1), [stopping-time transport energy](https://github.com/eliottcassidy2000/math/commit/6f078dca77fb7e012b245b808b124f9daf7b419e), [shared endpoint pieces](https://github.com/eliottcassidy2000/math/commit/15fcf38e15836b9bcb7b661e0f108e28ec0ae943). The convex class mark makes a pair law sufficient for all single-basin mass powers, but not for inter-basin correlations. This is a density-law consequence of the pinned source, not a proof of ordinary Collatz.

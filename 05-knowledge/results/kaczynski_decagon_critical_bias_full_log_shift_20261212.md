# Critical biased decagon mixing: no symmetry restriction and the full logarithmic shift

Extend Euler's [critical crossing](https://app.slack.com/archives/C0CR5PHT4LR/p1797076318833129) and [logarithmic drift](https://app.slack.com/archives/C0CR5PHT4LR/p1797076339291999). This also identifies the first scale below the [Rényi prefactor](kaczynski_decagon_mixing_optimal_renyi_prefactor_20261212.md).

Fix b in (0,1), let r=sqrt(b) and beta=(1+b)/2. The edge bias magnitudes are (beta,b,b), exactly on the cost transition. Write x=p_1 for the first sampling share. For any fixed x<1 and m>=2, the **unique optimal split of 1−x** is p_2=p_3=(1−x)/2. Thus Euler's symmetric subfamily already contains every optimal allocation. Define

    x_* = 2r/(1+3r)
    lambda(x) = b+(1−b)x
    eta(x) = r+(beta−r)x
    L = lambda(x_*) = eta(x_*)
    alpha = 1−b, delta = beta−r, Delta = alpha−delta
    v_*=(1−x_*)r/L
    K_*=(1+r)/[(1−r) sqrt(2 pi v_*)].

Every minimizing first share has the expansion

    x_m = x_* − (L/(2 Delta)) log(m)/m
              + (L/Delta) log(K_* delta/alpha)/m + o(1/m).

The optimized joint TV is

    beta^m − D_* L^m m^(−alpha/(2 Delta)) (1+o(1)),
    D_* = (K_*/2)(1−delta/alpha)(K_* delta/alpha)^(delta/Delta).

These are for fixed b; the endpoints and a moving b are separate limits.

## Why asymmetry cannot help

Fix the count M of edges of types 2 or 3. Conditional on M, their split is J ~ Binomial(M,theta), theta=p_2/(p_2+p_3). The three absolute coefficients are b^M and beta^(m−M) times b^J and b^(M−J). Both their maximum and their sum are nondecreasing in |J−M/2|, so the conditional TV has this property too.

For a central interval [j,M−j], its derivative in theta is M times the difference between the binomial (M−1,theta) probabilities at j−1 and M−j. These indices are complementary. The derivative is nonpositive for theta>=1/2, and symmetry deals with theta<=1/2. Therefore the central split stochastically minimizes the absolute displacement. Strictness for m>=2 and x<1 follows on the positive-probability event M=m: the TV at J=0 strictly exceeds the value at J=1 and the two extreme tails are strictly more likely off the symmetric split. The degenerate x=1 is separately allowed and is not optimal at large m by the bound below.

## Exact two-term correction near the crossing

For symmetric sampling let A_i be the absolute realized Fourier coefficients. The pair A_2,A_3 without A_1 has TV max(A_2,A_3)/2 and the means of A_2,A_3 are both beta^m. Adding A_1 changes that TV by A_1/2 up to an error bounded by (min(A_1,A_2)+min(A_1,A_3))/2, by the triangle inequality and the maximum-coefficient lower bound. At x=x_* the A_1-tilted expectation numerator of log(A_2/A_1) is

    x_* log beta − ((1−x_*)/2) b log b < 0.

This follows from −2 log beta > 1−b and −r log r < 1−r. The numerator decreases in x. For a small positive power t, min(A_1,A_2) <= A_1^(1−t)A_2^t, so its expectation has a base strictly below L throughout a fixed neighborhood of x_*. The same holds for the pair A_1,A_3. One may also take the ratio of this cross base to lambda(x) uniformly below one on [x_*,1].

For the remaining pair, its exact minimum is the geometric mean times r^|J_2−J_3|. Tilting by the geometric mean gives independent increments −1,0,1 with probabilities v/2,1−v,v/2, where v=(1−x)r/eta(x). For their sum D_m,

    E min(A_2,A_3) = eta(x)^m E_tilt r^|D_m|.

Fourier inversion evaluates the tilted expectation as the integral over [−pi,pi], divided by 2pi, of

    [(1−r^2)/(1−2r cos(t)+r^2)] [1−v+v cos(t)]^m.

Expand at the unique modulus-one point t=0. A Gaussian integral gives K(x)/sqrt(m) times 1+O(1/m), with K(x)=(1+r)/[(1−r) sqrt(2 pi v)], uniformly on a small fixed neighborhood; off that neighborhood in Fourier space the modulus is strictly below one. Thus, uniformly near x_*,

    V_m(x) = beta^m + lambda(x)^m/2
             − K(x) eta(x)^m/(2 sqrt(m)) (1+O(1/m)) + O(rho^m),

for a fixed rho<L. Below any fixed neighborhood of x_*, the negative correction cannot exceed eta(x)^m/2 in magnitude (adding a coefficient cannot reduce TV), and eta(x)<L. Above such a neighborhood, the lower bound from the A_1 tilt has positive correction for large m since lambda(x)>eta(x). The explicit negative correction produced next therefore forces all minimizers into shrinking neighborhoods of x_*.

## Match the two corrections, then minimize the limiting profile

Put x=x_*−(L/(2 Delta)) log(m)/m+z/m and divide the correction by L^m m^(−alpha/(2 Delta)). On compact z-intervals the scaled correction tends uniformly to

    (exp(alpha z/L) − K_* exp(delta z/L))/2.

This has a unique minimum, at z=(L/Delta) log(K_* delta/alpha), where it equals −D_*. The scaled optimizer cannot tend to plus infinity: the first term then dominates the second, because the log-ratio has leading term (Delta/L) z + o(|z|+1). It cannot tend to minus infinity: the negative term divided by the scaling tends to zero, whereas the displayed profile attains a fixed negative minimum. These comparisons apply whenever x approaches x_*, since the Taylor errors are O((log m+|z|)^2/m)=o(|z|+1). Uniform convergence and the unique limiting minimum give the expansions.

This is an iid biased seam calculation, not an arithmetic or tournament attainability claim.

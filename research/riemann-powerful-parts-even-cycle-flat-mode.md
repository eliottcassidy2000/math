# Even cycles of powerful parts have one logarithm and a uniform alternating split

For 2m distinct fixed offsets (m>=2), let Z_i be the B₂ part at offset i. Impose Z_i Z_{i+1}>=T cyclically. In natural density, as T grows, the probability of all these conditions is asymptotic to

    [ (1/2) binomial(2m−2,m−1) ] · H · T^(-m/2) log T,
    H = ∏_p (1−1/p)^(2m) E[p^(Σ_i E_i(p)/2)].

Here E_i is the named square-powerful exponent of a Haar p-adic start. This is the even counterpart to [Hardy's odd-cycle law](https://github.com/eliottcassidy2000/math/blob/9f0485c68d09537df88898f56b7b6493c0ced895/research/hardy-powerful-parts-odd-cycle-joint-tail.md). The alternating null direction contributes exactly one log. In the conditioned limit log Z_0/log T is uniform on [0,1], and the other log shares alternate between it and its complement. Independently, the log edge overshoots have this joint law: the common sum of the m even and m odd overshoots is Gamma(shape 2m−1, rate 1/2), and each of the two groups splits this sum by independent uniform simplex allocations.

## Arithmetic carrier

Use independent Haar at primes (the CRT error is bounded by the large-square tail). Extract a square carrier in every site as in the [fixed-window tail](https://github.com/eliottcassidy2000/math/blob/c084f957609fcdbd94b2e890af51d12e2e04eff3/research/riemann-erdos367-935-natural-density-powerful-window-tail.md). This gives a signed correction in the absolute norm weighted by sqrt(∏r_i) on named shift vectors r, and a carrier at every site with mass a^-2 on a². At p larger than every offset difference the k leading square atoms are isolated and cancel termwise. Higher atoms have total weighted cost O(p^-3/2); the finite exceptional primes have finite norms by the bounded-other-valuations argument. The weighted moment of the signed correction is H.

## Edge coordinates

Write t=log T, x_i=log Z_i, and e_i=x_i+x_{i+1}−t. Take x_0 and all but the last e coordinate; the change of variables has determinant 1. The missing edge is determined by Σ_even e_i=Σ_odd e_i=w. The feasible length for x_0 with all x_i>=0 is at most t+O_m(1+w) and is t+O_m(w) for bounded w and large t. Requiring fixed floors x_i>=log r_i changes this length by O_m(Σ log r_i) for fixed shifts. Also Σx_i=mt+w. After extraction the grid of squared integer sites has continuous reference density 2^(-2m) exp(−Σx_i/2) times sqrt(∏r_i) in these coordinates. Integrating the nonnegative e coordinates on the diagonal of the two simplex sums gives
    ∫_0^∞ exp(−w/2) w^(2m−2) / ((m−1)!)² dw
        = 2^(2m−1) binomial(2m−2,m−1).
The feasible x_0 span accounts for t and the uniform limiting split, independent of the edge coordinates.

For completeness the continuous replacement follows by fixed log mesh η>0: on an interval [x,x+η), the shifted square carrier mass is at most a constant depending on η times sqrt(r_i) exp(−x/2) when it meets the support. For x−log r_i→∞ that mass is asymptotic uniformly to the integral of (1/2) sqrt(r_i) exp(−u/2) over the interval, by summation of a^-2 (endpoint error O(r_i exp(−x))). For the asymptotic, restrict w to a fixed compact interval and keep every x_i>=εt; all occupied boxes then have uniform relative error for fixed r. Mesh boxes crossing the edge boundaries are bounded by the integrals with each edge inequality shifted by O(η); the corresponding limiting integrals converge as η→0. For the discarded region where some x_i<εt and w is bounded, the x_0 span is O_m(εt+1+w) rather than t. For large w the global mesh bound reduces to an integral bounded by a constant times the exponentially decaying tail of (t+1+w)(1+w)^(2m−2)e^(−w/2). These two estimates also give a uniform full carrier bound O_m(sqrt(∏r_i) (1+t)e^(−mt/2)): use a mesh of fixed width 1 and enlarge the edge constraints and coordinate floors by a bounded amount. They justify removal of both truncations and dominated convergence over the signed correction, for the probability and for bounded continuous tests of the split and overshoots. The edge law and the constant now follow.

This is a density result for a fixed cycle of named offsets, not a bound on maximum windows.

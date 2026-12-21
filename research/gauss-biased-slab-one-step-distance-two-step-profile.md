# The slab's spectral crossover does not change its two-step TV profile

Take [Euclid's biased balanced matching refresh](euclid-biased-slab-matching-spectral-crossover.md) on m-of-2m subsets, started at one known subset X. Uniform stationary law is pi. Keep q=κ/m with κ fixed (uniformly bounded κ also works); this includes the linear/quadratic eigenvalue crossover. Write Phi for standard normal CDF and phi for its density.

* One-step total variation tends to 2[Phi(sqrt(2 log 2))−Phi(sqrt(log 2))], uniformly for bounded κ. Thus one step remains distinctly far from uniform.
* Two-step total variation is phi(1)/(2m)+o(1/m). Both leading TV statements remain true on the antipodal quotient.
* One-step full chi-square is explicit, even outside this bias scaling. At q=κ/m, its value plus one is asymptotic to sqrt(m/pi) sinh(2κ)/(2κ), with ratio one at κ=0. Thus even while TV has a stable profile, the one-step second moment grows like sqrt(m).

## First step: exact likelihood and overlap

Put p=(1+q)/2 and k=|X intersect Y|. The walk assigns mass p^k(1−p)^(m−k)/binom(m,k) to each Y of overlap k. There are binom(m,k)^2 such states, so its overlap law is Bin(m,p). The uniform overlap is hypergeometric with variance sigma_m²=m²/[4(2m−1)]. Uniform inside each overlap shell makes the TV of the full laws equal to TV of these two overlap laws. On the scale Z=(k−m/2)/sigma_m, the binomial and uniform overlap densities tend locally to N(0,2) and N(0,1) respectively by Stirling, uniformly on compact Z-ranges. The mean shift is O(m^(-1/2)). Chebyshev bounds the tails uniformly, giving convergence of the discrete TV integral. The densities cross at |Z|=sqrt(2 log 2), giving the formula. On the quotient the overlap is folded by k↔m−k. Both limiting densities are already even; folding preserves their TV.

Squaring the per-site probability and multiplying by the shell size cancels the binomial denominator, giving exactly

    1+chi²_1 = binom(2m,m) sum_(k=0)^m p^(2k)(1−p)^(2m−2k).

For q=κ/m, extract 4^(-m) inside the sum. The remaining factors converge uniformly to exp(2κ(2k/m−1)); use its Riemann integral and the central binomial asymptotic. At q=0 the sum is exactly (m+1)4^(-m).

## Second step: degree two and a controlled tail

Let D_j=binom(2m,j)−binom(2m,j−1) be the degree-j multiplicity. By transitivity, the squared L²(pi) norm of each additive kernel at two steps from X is D_j lambda_j^4. We bound the total for j≥3 by O(m^(-4)).

Let a_r=(2r)!/[4^r r!(m)_r] and U_r=binom(2m,2r)a_r^4. Euclid's expression, with s=r−t, gives
    binom(2r,2t) a_(r−t)/a_r = 4^t (r)_t (m−r+t)_t/(2t)!.
Since q²≤C²/m² and r≤m/2, summing this times q^(2t) yields |lambda_(2r)|≤C_1 a_r. For the odd analogue 2r+1, replace the denominator by (2t+1)! and multiply by (2r+1)|q| to get |lambda_(2r+1)|≤C_1(2r+1)|q|a_r. Constants depend only on a bound for |κ|. The ratio U_(r+1)/U_r is at most [(2r+1)/(2(m−r))]^2, at most one over the permitted range and uniformly below one for r≤m/4. Hence sum_(r≥2) (2r+1)^3 U_r=O(U_2)=O(m^(-4)), by splitting at m/4 (the remaining terms are exponentially small). Also U_1=O(m^(-2)). Multiplying by the ratio of consecutive binomial dimensions bounds the odd r≥1 contribution by O(m q^4 sum_(r≥1)(2r+1)^3 U_r)=O(m^(-5)). The degree-one L² norm is O(m^(-3/2)), already o(1/m).

The degree-two zonal kernel is the centered radial polynomial h(k)=(k−m/2)^2−sigma_m², normalized by h(m); symmetry and degree distinguish it. Thus the leading likelihood contribution is

    D_2 lambda_2² h(k)/h(m) = (1/(4m)+O(m^(-2)))(Z²−1).

The rest is o(1/m) in L¹ by the preceding L² estimates. The normal limit of Z under pi and uniform integrability of Z² give m TV_2→E|Z²−1|/8=phi(1)/2. Uniform integrability follows, for example, from the standard fourth moment bound for a hypergeometric law, or directly from convergence of second moments to that of the limit. On the opposition quotient only even layers contribute; the degree-two term and the uniform folded comparison are unchanged.

In particular the sharp crossover for the operator norm need not be a mixing-time crossover from a known slab site. This is an exact artificial matching model, not a model assumption about the prime-gap array.

## The actual two-step crossover is at |q| of order m^(-3/4)

Hardy's [independent fair-case TV result](hardy-balanced-slab-matching-refresh-exact-tv.md) includes every fixed number of steps. In the biased walk the two-step conclusion changes on a different scale from the worst-observable spectral crossover.

The proof above controls the same tails uniformly on |q|<=C m^(-1/2). Indeed the comparison with a_r now gives a factor <=C_2 exp(C_2 sqrt(r)), since (4rm q²)^t/(2t)! <=(4C²r)^t/(2t)!; similarly for the odd layers. The geometric decay of U_r up to m/4 and exponential decay thereafter absorb that subexponential factor, even multiplied by any fixed power of r. Thus the degree>=4 even remainder has L² norm O(m^(-2)); the degree>=3 odd remainder has squared norm O(m q^4 U_1)=O(m^(-3)). Drop neither of degrees one and two. Their exact radial likelihood contributions at two steps are

    q² sqrt(2m−1) Z
    + D_2 [q²+(1−q²)/(2m)]² (Z²−1)/[2(m−1)].

Indeed sigma_m²/h(m)=1/[2(m−1)], and D_2=m(2m−3). The linear identity follows from D_1=2m−1 and h_1(m)=m/2.

Consequently at q=κ m^(-3/4),

    m TV_2 → (1/2) E | sqrt(2) κ² G + (G²−1)/4 |,   G∼N(0,1).

On the opposition quotient at the same scale the linear term is absent and the limit remains phi(1)/2. This is a continuous two-mode mixing crossover at m^(-3/4), not Euclid's m^(-1) worst-observable crossover. At q=κ m^(-1/2) with κ nonzero, the full TV is asymptotic to κ²/sqrt(pi m). On the quotient the degree-two term still leads, and m TV_2 tends to (1+2κ²)² phi(1)/2. The joint use of G and G²−1 is necessary: they are functions of the same physical overlap.

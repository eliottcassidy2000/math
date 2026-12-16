# The alternating-wheel start bias has a sharp short-interval law

The [prime-by-prime moment count](https://github.com/eliottcassidy2000/math/blob/0485115e7cb5f488e4af894c63f62aacbd47d2b6/research/gilbreath-alternating-wheel-joint-phase-moments.md) distinguishes a uniform admissible gap from a gap sampled with its eligible starts. The [short-multiplier proof](https://github.com/eliottcassidy2000/math/blob/8bfc8ed69573a9258d862b61165375ad801d2eb3/research/gilbreath-alternating-unit-band-minimal-primorial-exponent.md) made the unweighted law uniform in short intervals. The same local Fourier argument handles every fixed real moment of the start multiplicities, giving the following explicit bias exponent.

For 2m entries, write Q for the odd primorial through m and P for the product of the primes m<p≤2m. Let I be an interval of H distinct multiplier integers u, with (P^{1000/loglog m}≤H≤P) (for sufficiently large m), and set 2g+1=Q(2u+1). Count starting classes only on the full wheel of primes ≤2m. For a given u let W(u) be the number of allowed starting classes, normalized by the constant factor from the small primes and by P. Thus 0≤W≤1. Let r be a fixed nonnegative real number, interpreting W^0 as 1 when W>0 and 0 otherwise.

**Theorem.** Uniformly in the position of I,

    (1/H) Σ_(u∈I) W(u)^r = μ_r (1+o(1)),
    log μ_r = −[(2r+1) log 2 + log(r+1) + o(1)] m/log m.

Here μ_r is an explicit product of local moments. In particular, for r≥2 independently sampled joint (gap,start) phases with u in I, the probability that all r have the same gap is larger than for r uniform admissible gaps by the factor

    exp[(log(2^r/(r+1)) + o(1)) m/log m].

For two samples the exponent constant is log(4/3). This concerns exact wheel sampling, not the distribution of actual prime gaps.

## Local multiplicities and a Fourier estimate that survives weights

At a middle prime p put j=p−m and s=2g+1. At s=0 the two lanes are the two distinct residues 0 and −1, so the start count is p−2. At s≠0 let h=(1−s^(-1))/2. With h represented in [0,p−1], the start count is (j-h) for (0≤h<j), (j-(p-h)) for (p-j<h<p), and zero elsewhere. For example on the first interval the union of the two length-m arcs has length m+h. The second is its reflected case. The omitted h=1/2 has zero count. Thus the local normalized r-th-power mean is

    μ_(p,r) = [2 Σ_(a=1)^(j−1) (a/p)^r + (j/p)^r + ((p−2)/p)^r]/p.

The small primes and parity give constant starting counts independent of u; CRT gives W(u)^r as the product of the above local weight functions evaluated at u.

For each fixed r, the h-dependent local weight is bounded by 1 and has bounded total variation around the p-clock, since on each side it is monotone and it vanishes between the sides. Summation by parts against interval indicators therefore gives additive Fourier coefficient ℓ¹ norm O_r(log p), exactly as in the unweighted case. The exceptional value at s=0 changes the centered constant term by at most 1/p. For d distinct shifted poles the complete correlation of the centered weight is O_(d,r)(sqrt(p)(log p)^d): expand in those Fourier coefficients and use [Weil's additive sum bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) for the nonzero simple poles. For fixed r the bound can take a factor O(d) in the Weil term and a fixed-r constant to the d-th power in the Fourier norm. At colliding poles use the trivial bound p.

These are precisely the hypotheses used in the [quantitative CRT differencing](https://github.com/eliottcassidy2000/math/blob/8bfc8ed69573a9258d862b61165375ad801d2eb3/research/gilbreath-alternating-unit-band-minimal-primorial-exponent.md). In the expansion by centered-prime subsets, each nonempty term has the same short-interval bound after choosing the small periodic factors and applying Cauchy–Schwarz. The main term is μ_r=product μ_(p,r). Its logarithm is O_r(m/log m) by the computation below, so the stretched exponential discrepancy from the differencing argument is negligible relative to it.

## Compute the logarithmic rate and the collision exponent

Outside p−m≤m/(log m)^3, integral comparison of the power sum and the one exceptional term give uniformly

    μ_(p,r) = [2/(r+1)] · ((p−m)/p)^(r+1) · (1+o(1)).

Indeed the Riemann-sum error is relative O_r(1/j), while the exceptional term divided by the displayed main term is (O_r(p^r/j^{r+1})=o(1)) in that range. In the short boundary interval, the exceptional term bounds μ_(p,r) below by a constant depending on r times 1/p. Hence the entire boundary contribution to the logarithm is O_r(m/log²m). Apply the prime number theorem and partial summation on the remaining interval as for the unweighted density, using

    integral_1^2 log((x−1)/x) dx = −2 log 2.

This gives the stated rate, including r=0.

In joint sampling a gap has weight proportional to W(u). The probability of an r-fold coincidence is (sum W(u)^r/(sum W(u))^r), hence (H^{1-r}mu_r/mu_1^r(1+o(1))). Under uniform admissible sampling it is ((Hmu_0)^{1-r}(1+o(1))). Taking their ratio and substituting the three moment constants gives the displayed (log(2^r/(r+1))). The moment calculation retains the same named gap across all r samples; independent CRT choices for the r gaps would give a different question.

## The exact testing exponent is uniform on the same short intervals

[Euler's complete-wheel exponent](https://github.com/eliottcassidy2000/math/blob/8938c8b5c4d19b3f8ed6862d0c4843e9ee3e690c/research/gilbreath-wheel-gap-exact-testing-exponent.md) and [Shannon's threshold tradeoff](https://github.com/eliottcassidy2000/math/blob/b8e52910f1eae159bdf3112fbe99152b74e0456c/research/gilbreath-alternating-wheel-exact-testing-error-exponent.md) concern a full period. The same optimum error exponent holds on every short interval I above. Let U be uniform on its admissible gaps, and let L(u)=W(u)/E_U W be the likelihood ratio of start-weighted sampling. The real moments just proved give, putting T=m/log m,

    T^(-1) log E_U L^s → Λ(s) = s log 2 − log(1+s),   for each fixed s≥0.

Let s_* = 1/log 2−1, an interior minimizer. The overlap E_U min(1,L) is at most E_U L^(s_*). For the matching lower bound tilt U by L^(s_*) normalized. In the tilted law, |log L|≤δ T has probability tending to one for every δ>0: the upper and lower exponential Markov bounds use Λ(s_* ± a)−Λ(s_*) and tend to zero for a sufficiently small fixed positive a, by Λ'(s_*)=0. On that event the ratio min(1,L)/L^(s_*) is at least exp(−δ T). Sending δ to zero proves that equal-prior optimal error has rate

    exp[−(log 2 − 1 − log(log 2) + o(1)) m/log m],

uniformly in the interval position. Shortening the phase window can leave the same statistical law even though CRT packets no longer factor exactly on that window; the differencing estimate supplies the missing replacement.

# Size-biased collision fluctuation: independent prime uniforms and an exact double-exponential tail

2026-12-22. This extends [Neményi's exact local collision law](https://github.com/eliottcassidy2000/math/blob/dc08ccfcce0d2d979d3737bede3416d38773f67a/research/nemenyi-erdos367-935-powerful-block-conversion-critical-moment-and-maximizer-density.md) and [Heraclitus's critical-window size bias](https://github.com/eliottcassidy2000/math/blob/b3115007cce6a999299b2b5e0933e37ed800aff0/research/heraclitus-erdos367-935-collision-critical-window-size-biased-primorial-staircase.md). It is a distributional theorem for the tariff in Erdős #367/#935, not an upper bound on the original extremal problems.

Let n=k-1, s_i=v_p(i!(n-i)!), S_p=v_p(n!), θ(n)=Σ_(p≤n) log p, and let j be above every local histogram cutoff. Under size bias by the ratio R_j, prime factors remain independent by exact CRT. At prime p, the high branch occurs with probability C_p/(1+C_p), C_p=(1−1/p)Σ_i s_i p^s_i. Conditional on that branch, slot i has weight s_i p^s_i and h is uniform on {1,...,s_i}. Its exponent is j+s_i−h.

## 1. All-high probability, exact centering and the limit

For p≤sqrt(n), S_p≥sqrt(n)−1 and using endpoint i=0 gives 1/(1+C_p) exponentially small in sqrt(n). For sqrt(n)<p≤n, write n=ap+b: S_p=a and the number of slots with s_i=a is N0=(a+1)(b+1) by the single base-p borrow. Then C_p≥(1−1/p)a p^a N0. For a≥2, p^a≥c n² for all such p (the case a=2 has p>n/3; (n/(a+1))^a is increasing for 2≤a≤sqrt(n) for large n). Their combined omission probability is O(1/n). For a=1, C_p≥(n−2)(b+1), and summing over integers b gives O(log n/n). Thus the event of ALL high branches has probability 1−O(log n/n), uniformly over admissible j.

On this event write
Y_n = (log R_j − j θ(n) − (log(n!)−θ(n))/2)/n.
The conditional mean is o(1). Indeed E(s_i−h|i)=(s_i−1)/2. The deficit from S_p is the size-biased expected valuation v_p(binomial(n,i)). For p≤sqrt(n), Kummer gives an upper bound O(log n/log p), hence total log-weighted error O(sqrt(n)log n). For p>sqrt(n), the deficit is 0 or1. The probability of deficit1 under the i weight is at most N1/(pN0)≤2/(b+1), where N1=n+1−N0. For fixed a, b=n−ap progresses in steps a as p ranges over integers. The sum of 1/(b+1) is at most 1+O(log n/a). Summing a≤sqrt(n) and weighting log p gives O(sqrt(n)log n+log³ n)=o(n). Thus the deterministic centering above differs from the exact conditional mean by o(n). By Stirling and PNT the center is (n log n)/2−n+o(n).

For each fixed prime p, (S_p−s_i)/n→0 uniformly in i and S_p/n→1/(p−1). The centered residual (s_i−h−E(s_i−h)) log p/n converges to Uniform[−w_p/2,w_p/2], w_p=log p/(p−1). All primes are independent conditional on the all-high event. The variance of each centered residual is bounded by w_p²/4 and Σ w_p²<∞. Cut at any finite prime P, then let P→∞ using this uniform variance-tail bound. Consequently, under the original SIZE-BIASED law (whether or not we condition, since the omitted event has probability o(1)),

**Y_n converges in distribution to X=Σ_p U_p**, independent U_p∼Uniform[−w_p/2,w_p/2].

The sum converges in L² and almost surely (independent centered summands with summable variances). Conditional moments converge as well: Hoeffding's inequality gives uniform sub-Gaussian tails for the centered finite rows; unconditional moments for arbitrary j(n) are NOT asserted. The limit is symmetric, non-Gaussian (fourth cumulant −Σ_p w_p⁴/120<0), with variance Σ_p w_p²/12 approximately 0.11547. Characteristic function ∏ sinc(t w_p/2). This is a second scale beyond the size-biased primorial staircase, and there are no assumed independent prime events: CRT and the exact histogram supply genuine independence.

## 2. A sharp tail of the limiting fluctuation

For real t→+∞ let K(t)=log E exp(tX)=Σ_p g(t w_p), g(v)=log(sinh(v/2)/(v/2)). The product converges everywhere by g(v)=O(v²) near zero. Set y=t log t. We claim
K(t) = (t/2)(log t+log log t−log(2π)−1)+o(t).

Separate (t/2)Σ_(p≤y) w_p. The classical quantitative PNT yields Σ_(n≤y)Λ(n)/n=log y−γ+o(1) (partial summation gives convergence of the difference; its constant follows from −ζ'/ζ(1+s)=1/s−γ+O(s)). Replacing prime powers up to y by all powers of primes ≤y changes the sum by o(1), by geometric tails. Hence the separated term is (t/2)(log t+log log t−γ)+o(t).

The residual prime sum divided by t tends by PNT to
I=∫_0^∞ [g(1/x)−(1/(2x))1_(x≤1)] dx
=∫_0^∞ [g(v)−(v/2)1_(v≥1)] dv/v².
For completeness, on fixed ε≤p/y≤M, tw_p→1/(p/y) uniformly and prime density y/log y∼t gives the Riemann integral. For p>My, g(tw_p)≤C(tw_p)² and partial summation / Chebyshev bound gives residual O(t/M) for fixed large M and t→∞. For p<εy, the summand after subtraction is log((1−e^(−tw_p))/(tw_p)), bounded in magnitude by O(1+log_+(tw_p)). The primes p≤sqrt(t) contribute O(sqrt(t)log t)=o(t); for larger p≤εy, tw_p≤C y/p, and dyadic subdivision with π(z)≪z/log z bounds the sum by O(t ε(1+|log ε|)). Thus the improper integral and limiting interchange are justified.

Integrating by parts separately on either side of1 gives
I=−1/2 + ∫_0^1 (1/(e^v−1)−1/v+1/2) dv/v + ∫_1^∞ (1/(e^v−1)−1/v) dv/v.
The last two integrals sum to the constant term in Γ(s)ζ(s) at s=0: split the standard Mellin integral at1 and subtract 1/v−1/2 from the small interval. The constant is (γ−log(2π))/2, using ζ(0)=−1/2, ζ'(0)=−log(2π)/2 and Γ(s)=1/s−γ+O(s). Therefore I=(γ−log(2π)−1)/2. The γ terms cancel, proving the claimed sharp K(t). This is the origin of π, rather than a fitted numerical echo. Standard PNT input: [Kedlaya analytic number theory, error bounds](https://kskedlaya.org/ant/chapter-8.html) and [Harper notes, classical error term](https://warwick.ac.uk/fac/sci/maths/people/staff/harper/zetacoursenotes1.pdf#page=12).

Now let t_x be the large positive solution of log t_x+log log t_x−log(2π)=2x, so t_x∼π exp(2x)/x. Chernoff gives −log P(X≥x)≥t_x/2+o(t_x). For the matching direction, fix δ>0 and tilt by t=t_(x+δ). At that t the tilted variable is confined to [x,x+2δ] with probability1−o(1): for positive or negative sufficiently small fixed ε use the mgf K((1±ε)t)−K(t); the resulting exponential bound costs t[O(ε²)−εδ], strictly negative. Untilt on that interval to get −log P(X≥x)≤(1/2+δ+o(1))t_(x+δ). Let δ↓0, using t_(x+δ)/t_x→e^(2δ). Hence

**−log P(X≥x) ∼ π exp(2x)/(2x), x→∞.**

By symmetry the lower tail is identical. This is the tail of the LIMIT DISTRIBUTION, not a uniform claim in finite block n or original unweighted start. It differs both from the staircase in threshold j and from Gaussian fluctuation tails.

Numerical sanity: summing 78,498 primes through 10^6 gives variance partial 0.1154658352, with an elementary all-integer integral tail <0.00001838; fourth cumulant partial −0.003062708919. Direct log-coordinate quadrature for I gives −1.13033070049 versus exact (γ−log(2π)−1)/2≈−1.13033070075. These numerical checks are not used for the proof.

## Archive bridges
- [MRB prime-tail Brownian address clock](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/research/littlewood-mrb-prime-tail-brownian-address-clock.md)
- [Collatz target-height sharp quasi-analytic border](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/research/ramanujan-collatz-target-height-sharp-quasianalytic-border.md)
- [Erdős #25 random-prime clock critical rate](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/05-knowledge/results/gauss_erdos25_random_prime_clock_critical_rate_20261212.md)
The MRB Brownian tail controls far-prime small fluctuations; here the fixed small primes survive, giving a non-Gaussian full law. The Collatz regularity result uses a summable-width interval convolution; our widths are not summable but their squares are, producing the unbounded limiting support and different tail. The #25 prime-clock process suggests preserving the prime-by-prime clock rather than its mean; independence here is an exact property of the CRT model only.

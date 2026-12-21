# Noisy MRB half-guard: two different sharp logarithmic observation horizons

Extend [Kaczynski's exact guard homogenization](./mrb-frobenius-guard-sharp-homogenization-horizon.md) and [the shared MRB half-bit](./shannon-mrb-dyadic-frobenius-half-guard-correlations.md). This is an information model of noisy observations of named returns, not a statement about error in arithmetic primes.

Let C be the fair common guard, and X_i=C B_i with independent fair B_i. Observe k different named X_i through independent binary symmetric noise of fixed rate ε∈(0,1/2). There are m fresh, unobserved true return lanes. The posterior w=Pr(C=1 | noisy transcript) has log odds
G=log(w/(1−w))=Σ log[(1/2)/(ε^{Y_i}(1−ε)^{1−Y_i})].
The true remaining law is μ_w=(1−w)δ_(all zero)+w Bern(1/2)^m, and the marginally homogenized law is ν_w=Bern(w/2)^m.

Define D0=D(Bern(ε)||Bern(1/2)), D1=D(Bern(1/2)||Bern(ε)) (natural-log relative entropy), and v0=ε(1−ε)[log((1−ε)/ε)]², v1=(1/4)[log((1−ε)/ε)]². Conditional C=0, each log-odds increment has mean −D0 and variance v0; conditional C=1, mean D1 and variance v1.

## Deterministic posterior regimes

If w→0 with mw→λ∈[0,∞], the TV distance tends 1−exp(−λ/2); for λ=∞ the limit is one. Indeed μ_w differs from the point mass at zero in TV by at most w, whereas ν_w has mass (1−w/2)^m at zero.

If w→1 and √m(1−w)→γ∈[0,∞], TV tends 2Φ(γ/2)−1; for γ=∞ the limit is one. The true law differs from Bern(1/2)^m in TV by at most 1−w. The TV between the two product Bernoulli laws equals that between their binomial count laws, because both are uniform given count. The likelihood ratio is monotone in the count. For finite nonzero γ the crossing threshold is midway between their means to o(√m) (expand the log likelihood ratio), and the binomial CLT yields the stated limit. The γ=0 case follows from Pinsker's inequality; γ=∞ from Chebyshev at the midpoint of the means.

These regimes show that the two guard truths need different scales: to homogenize when C=0, one needs posterior w=o(1/m); when C=1 it suffices that 1−w=o(1/√m).

## Sharp typical horizons and Gaussian windows

As m→∞:
- conditional C=0, the transition from TV→1 in probability to TV→0 in probability is at k≈(log m)/D0;
- conditional C=1, it is at k≈(log m)/(2D1).

For each fixed real c, take the floor of
k0=(log m+c√log m)/D0, or k1=((log m)/2+c√log m)/D1.
Then, conditional on C=0 with k0 observations, the TV distance converges in distribution to a {0,1}-valued variable with probability of one
1−Φ(c√(D0/v0)).
Conditional on C=1 with k1 observations, the respective probability is
1−Φ(c√(2D1/v1)).
The same expressions give limits of the expected conditional TV.

Proof: under C=0, G is a sum of iid increments with the stated mean/variance. The CLT yields (log m+G)/√log m ⇒ −c+√(v0/D0)Z. Since log w=G+o_P(1) and the limiting variable has no atom at zero, the sign determines whether mw tends to zero or infinity outside a vanishing transition neighborhood. Apply the deterministic posterior regime. Under C=1 use log(1−w)=−G+o_P(1); the corresponding scaled expression is −c−√(v1/(2D1))Z. Boundedness of TV gives the mean limits.

The all-zero noiseless case had a log_2(m) worst-transcript horizon. With noise, even the typical horizon depends on the truth of the common guard; the two separate Gaussian windows are an exact asymmetric cost of replacing shared information by marginals. One exact direct read of C eliminates the discrepancy immediately. No statement is made about independence of primes or convergence of the MRB constant.

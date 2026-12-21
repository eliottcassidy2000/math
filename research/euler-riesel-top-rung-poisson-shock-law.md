# Top-rung losses are precisely a Poisson coverage law

This is an exact distributional representation of the [marked lift census](./hadamard-riesel-no-gaps-in-marked-deck-lift-periods.md), sharpening the [pair-dependence law](./euclid-riesel-deck-lift-period-deficit-association.md). It concerns the odd integral clock and holds in each marked seam fiber, with no average over the seam.

For each p^a exactly dividing d let m_p=d/p^a, and set
```
c_p=2 log(p) m_p (1+p+...+p^(a-1)).
```
Independently for each p generate a Poisson(c_p) count. Each point labels a random subset of the primes other than p: include q≠p independently with probability 1−1/q; never include p. Mark a prime as covered if any point includes it. Then the set of primes at which the lifted deck period retains the full exponent in d has exactly the law of the covered set.

Indeed for a subset S let F(S) be the probability that every prime in S loses its top rung, so the period divides d/product_(q in S) q. All of these strides admit all seam values. The fixed-count formula in the cited census gives
```
log F(S) = − Σ_(p|d) c_p [ 1 − product_(q in S, q≠p) 1/q ].
```
Here a stride reduction at p itself leaves the p-power part's fixed count and seam image unchanged. A reduction at q≠p cuts the block multiplicity by q. In the Poisson law a point of type p avoids S with probability product_(q in S,q≠p) 1/q. Poisson thinning gives exactly the displayed probability of every point avoiding S. Inclusion–exclusion determines the law of a finite random set from these probabilities.

In particular the entire vector of top-rung deficits is positively associated, not just pairwise positively correlated: thin the process into independent counts for the individual nonempty labels. The loss indicators are all decreasing functions of those counts; any two increasing statistics of the loss indicators therefore have nonnegative covariance by the product-measure correlation inequality (or induction on the independent counts, using the one-coordinate covariance inequality). This only asserts association for top-rung deficits, not all lower valuation digits.

The higher-order log interactions have an exact alternating sign and a precise vanishing condition. For a nonempty set S of primes define
```
J(S) = Σ_(U⊆S) (−1)^(|S|−|U|) log F(U)
     = (−1)^|S| product_(q∈S)(1−1/q) Σ_(p∉S)c_p.
```
For a type p in S the mixed difference vanishes because that summand is independent of inclusion of p. Otherwise the difference factors into the displayed product. Hence every nonempty proper subset gives a nonzero interaction; the full-order interaction vanishes identically. At d=105, J({3,5})=16 log 7 as already seen in the pair law, but J({3,5,7})=0 even though every pair is strictly dependent. The zero is a statement about the mixed difference of log failure probabilities, not independence of the three loss indicators.

In this representation a prime-power clock has no covered top rung, and a two-prime clock has independent coverage because each point can carry only the other prime. With three or more primes, a single point can preserve several top rungs at once. This supplies a joint mechanism for the integral deck statistic, not an arithmetic Riesel covering or a claim about primality.

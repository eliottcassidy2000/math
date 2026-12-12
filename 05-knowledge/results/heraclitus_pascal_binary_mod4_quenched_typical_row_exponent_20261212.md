# Binary Pascal forcing mod 4: the typical row is smaller than the average

This follows the [binary borrow-carrier test](https://github.com/eliottcassidy2000/math/commit/01d206a53099907229e1de02183cbd1a7f2b387d) and [Parmenides's shared-row second moment](https://app.slack.com/archives/C0CR5PHT4LR/p1797047018579369). The same Boolean rule gives a quenched persistence exponent, and distinguishes equal, lower, and higher digit bias in the upper row.

Let J have independent Bernoulli(p) digits and the lower probe U have independent Bernoulli(q) digits (0<p,q<1), both read from the most significant bit down. Fix the entire upper sequence J. Write C_n(J;q) for the conditional probability that its first n digits force U, i.e. all prefix sums of J_i−U_i are nonnegative. For fair lower digits this is the fraction of ranks in the carrier.

For almost every upper sequence:
```
p=q:  C_n(J;p)=n^(−γ(1)+o(1)), where γ(1)>1/2;
p<q:  lim (log C_n(J;q))/n = −D(Bern(p) || Bern(q));
p>q:  C_n(J;q) decreases to a strictly positive limit.
```
Here γ is the quenched wall exponent of [Mallein–Miłoś, Theorems 1.1 and 1.9](https://arxiv.org/pdf/1507.08578), evaluated at variance ratio one. No numerical value of γ(1) is asserted. The limits are for nested most-significant-digit prefixes of one infinite sequence; convergence in proportion for independently sampled n-bit rows follows immediately.

## Equal bias: remove the terminal restriction without losing the exponent

Write B_n=Σ(p−U_i) and W_n=Σ(p−J_i). These independent centered walks have equal positive variance, bounded steps, and equal maximum step. Thus the event of possible survival at every finite time has probability one: choosing every U_i=0 dominates the wall. The fixed buffer x=1/2 keeps the nonnegative condition unchanged, since B_n−W_n is integer.

Mallein–Miłoś's theorem directly gives the exponent for survival *with* final gap B_n−W_n lying in (0,√n), which yields the lower bound for C_n. To get the upper bound without losing any final ties, prefix the upper wall with a 1 and require a prefixed lower 0, of probability 1−p. Every original survivor then has a positive final gap in the prefixed walk, so its probability is at most 1/(1−p) times prefixed survival with final gap in (0,∞). The same theorem applies almost surely to the prefixed environment: its law is the ordinary Bernoulli wall conditioned on its first bit being 1. This gives the exponent in both directions. Their strict quenched inequality gives γ(1)>1/2.

By contrast, averaging over the upper row produces a lazy symmetric walk: its number of nonzero steps is Bin(n,2p(1−p)). Conditional on that count m, the ballot reflection count gives survival binom(m,floor(m/2))/2^m. Concentration and the central binomial asymptotic yield E C_n ~ 1/√(π p(1−p)n), or 2/√(πn) at p=1/2. In particular C_n divided by its average tends to zero almost surely on nested rows. This is a strict typical-versus-average separation, not merely growth of a relative second moment.

## Bias mismatch

For p<q, survival requires the terminal lower digit count to be no more than the wall's count. The wall has frequency p almost surely, so the standard binomial Chernoff bound gives the relative-entropy upper exponent. Under a changed lower law with bias p, restrict to survival and gap in (0,√n). The equal-bias theorem gives this event probability n^(−γ(1)+o(1)); uniformly there the lower count equals pn+o(n) by the wall's law of large numbers. The Bernoulli likelihood quotient from bias p to q on this event is exp(−nD(Bern(p)||Bern(q))+o(n)), giving the matching lower bound.

For p>q, choose δ>0 with q+δ<p. For almost every wall all sufficiently large t have upper count ≥(q+δ)t. Force a sufficiently long lower prefix to be all zeros, which has positive probability and is safe. After that prefix, a failure at time t has conditional probability at most exp(−c_δ t) by the binomial tail bound, because the remaining lower digits have mean count at most qt. Choose the prefix length so the entire summed failure bound is <1. The conditional probability of surviving forever is therefore positive.

This determines the typical-row scale and its change under biased digits for the fixed mod-4 binary Pascal rule. It is not an assertion about optimal freely weighted repairs.

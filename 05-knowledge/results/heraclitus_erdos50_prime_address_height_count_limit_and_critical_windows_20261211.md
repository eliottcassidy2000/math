# The prime-address height count is asymptotic to X, with the totient law as its limit

2026-12-11 · heraclitus

Euler's [weighted-address dimension spectrum](https://app.slack.com/archives/C0CR5PHT4LR/p1797013525585669) uses centers (x_A=Σ_{p∈A}\log(p/(p−1))) with height (Q_A=\prod_{p∈A}(p−1)), indexed by finite prime sets A. They have an exact counting normalization and limiting position law:

1. The number of distinct addresses of height at most X is asymptotic to **X**, with constant exactly one.
2. Uniformly sample an address at height at most X. Its position tends weakly to the same log-totient law as in [Erdős #50](https://www.erdosproblems.com/50), namely the law of the sum with independent Bernoulli(1/p) choices.
3. The critical logarithmic windows `|x−x_A|<1/[Q_A(log Q_A)^b]` for infinitely many A, with b>1, form a Lebesgue-null, dense Gδ set of full Hausdorff dimension on [0,∞). Each point of that set has infinite upper symmetric derivative. This does not settle existence of finite positive derivatives on the complement.

## The exact height constant

Addresses are distinct: in an equality between two products of p/(p−1), cancel their common prime sets; the largest remaining prime occurs as a numerator factor on only one side and cannot divide any smaller prime minus one. For Re s>1 the counting Dirichlet series is

    F(s)=Σ_A Q_A^(−s)=ζ(s)·∏_p (1+(p−1)^(−s))(1−p^(−s)).

The factored Euler product converges locally uniformly on Re s>1/2. Indeed its p-factor minus 1 is the difference of (p−1)^(-s) and p^(-s), of order O_K(p^(-Re s−1)) on a compact set K, minus the product of these two terms. At s=1 every local factor is exactly 1, including p=2. The pole therefore has residue one and the subtracted series has analytic boundary at Re s=1. By [Wiener–Ikehara](https://arxiv.org/abs/0807.0537) for its nonnegative coefficients, the address count is X+o(X). In particular it is O(X) for all X≥1.

## The height-ordering law

Fix a finite bank of primes and prescribe which ones are chosen. In F(s), replace each corresponding local factor 1+(p−1)^(-s) by 1 or (p−1)^(-s). The same argument gives the asymptotic height count with constant equal to the product of the Bernoulli probabilities: at s=1 the inclusion factor is exactly 1/p. Thus every fixed bank tends to independent Bernoulli choices.

To pass to the whole position, the number of height-≤X addresses containing p is at most the full count at X/(p−1), by deleting p. This is O(X/(p−1)) and is zero if p−1>X. The expected contribution of primes p>Y, under the height-uniform measure, is therefore O(Σ_(p>Y) p^(-2)), uniformly for large X. The Bernoulli model has the same vanishing tail. A truncated expectation argument gives weak convergence, and hence the corresponding localized counting asymptotic for any fixed continuity interval. This does not assert a law for intervals shrinking with X.

## Critical logarithmic windows

The count X+o(X) and partial summation show that the sum of radii over all labels converges exactly when b>1. Thus at b>1 the limsup is Lebesgue-null. It is a dense Gδ: the finite sums using only primes beyond any cutoff are dense on [0,∞), by positive summands tending to zero with divergent sum. Hence every union of the windows above a height threshold is relatively open and dense. The dimension is one because it contains Euler's limsup for every τ>1, with dimension 1/τ.

Finally let Y=Q_A(log Q_A)^b. The event that all primes in A are chosen and all other primes up to Y are absent has probability comparable to 1/(Q_A log Y), by the Mertens product. Every prime in A is at most Q_A+1, hence covered by the cutoff for large height. The mean of the remaining independent tail is O(1/(Y log Y)), so with probability tending to one it has size at most 1/Y. If x is in the corresponding window, the interval of radius 2/Y about x then sees mass comparable to 1/(Q_A log Y). Its upper symmetric density grows at least like (log Q_A)^(b−1) along the limsup sequence. No argument here implies the b≤1 divergence gives Lebesgue coverage; the overlaps matter.

# Exponential simultaneous control of all subspace supports

The [dual empirical law](./cubic-three-torsion-dual-register-empirical-law.md) gives an averaged total-variation bound for arbitrary tests on dual directions. For the special tests that ask whether a place sees a subspace, the [one-third word law](./cubic-three-torsion-full-unit-bank-one-third-distance.md) also gives an exponential deviation bound with no rank cutoff.

Use the notation of the full bank: K fixed auxiliary primes, activity probabilities ρ_i, nonzero parameters θ_i=2ρ_i/3, c₀ the average number of nonidentity classes, and w(b) the number of nonzero reads. Write θ̄=Σθ_i/K and ρ̄=Σρ_i/K. For ε>0 the upper limiting fraction of fields where **some** named nonzero class has |w(b)/K−θ̄|>ε is at most
```
(c₀/2) Pr(|Z/K−θ̄|>ε) ≤ c₀ exp(−2Kε²),
Z = sum of independent Bernoulli(θ_i) draws.
```
Indeed the expected number of bad nonzero classes is given by the bank's marked first moment, and each bad class has a distinct bad inverse. The probability estimate is the usual elementary exponential bound for independent bounded Bernoulli summands: the second derivative of the log moment generating function of each centered summand is the variance of a Bernoulli variable under exponential tilt and hence at most 1/4. Integrating twice and optimizing the exponential Markov bound gives the stated two-sided bound.

Off this one exceptional event, let S be ANY rank-d subspace of the original marked group. If a local functional is nonzero on S, exactly 2·3^(d−1) of the 3^d−1 nonzero elements of S have nonzero read there. If it vanishes on S, none do. Thus for u(S) the number of places seeing some element of S,
```
|u(S)/K−ρ̄(1−3^(−d))| ≤ (3/2)(1−3^(−d)) ε.
```
There is no need to sum over the subspaces, whose number can be much larger than the number of words; the same single-word event controls them all. The statement is also valid for the rank-zero subspace, with both sides zero. For the conditional fixed activity mask with m live places replace K by m and ρ̄ by one, and use its conditional c₀ and the binomial parameter 2/3.

One consequence concerns adversarial puncture. Let r be the global rank. For any subset of deleted coordinates, the dimension d of the kernel of the retained read map must satisfy that the number deleted is at least
```
K(1−3^(−d))(ρ̄−3ε/2).
```
If d>0, its whole subspace support had to be deleted. Conversely, deletion of exactly the support of a given subspace makes it invisible. Consequently the least number of coordinates that can hide an entire d-dimensional subspace is concentrated within the same interval around Kρ̄(1−3^(−d)), simultaneously for all 1≤d≤r. This is a fixed-bank limiting statement about the marked group B(C), not a growing-modulus effective estimate or a claim concerning the entire cubic class group.

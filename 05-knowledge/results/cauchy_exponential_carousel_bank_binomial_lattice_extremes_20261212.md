# Exponential carousel banks have a binomial lattice extreme law

The cube-root barrier for [uniform incoherence](https://app.slack.com/archives/C0CR5PHT4LR/p1797057369228639?thread_ts=1797042152.319319) does not bound the size of banks admitting a controlled *global* distance extreme. At 2n vertices, for every fixed 0<R<log 2 there exist deterministic banks of exp(Rn+o(n)) distinct completion classes whose nearest distance to one uniform class obeys an explicit binomial lattice law. This is not the finite-Gaussian uniform rectangle claim about arbitrary per-root thresholds in the [written-out cube-root construction](https://github.com/eliottcassidy2000/math/commit/8c42f3ffe3fa1b415eeb8a34003ae915e3c85974/). The bank below is nonconstructive (or an exhaustive search); the proxy is binomial, not Gaussian.

Let S_n be a sum of n iid fair signs and p_n(a)=Pr(S_n>=a), with a of parity n. Put K=floor(exp(Rn)). Let t in (0,1) be the unique solution I(t)=R for
```
I(t) = ((1+t)/2)log(1+t) + ((1-t)/2)log(1-t).
```
For thresholds a_n with a_n/n -> t and K(2n)p_n(a_n)-> lambda in (0,infty), the count of roots whose best signed shifted score reaches a_n converges to Poisson(lambda), with respect to a uniform target and a typical frozen bank. The nearest distance has P(n-2D_min<a_n)-> exp(-lambda), by the [ambient completion metric](https://github.com/eliottcassidy2000/math/commit/971691dd82e82ad3edccac5aac1a5af7f83adad9). The same statements hold with o(1) distance from the Poisson proxy using the varying finite-n parameter K(2n)p_n(a_n) when this parameter stays bounded.

For K as specified, the extreme score is
```
n-2D_min = tn + log(n)/(2 atanh(t)) + O_P(1).
```
There is no claim of a continuous Gumbel limit at this scale. Changing a_n by one lattice step (2) multiplies the limiting Poisson parameter by (1-t)/(1+t).

## One random root against a frozen typical target

Choose K independent uniform sign words as roots, with an eventual deduplication. For a target y, its k=n shifted coefficient rows T^j y, 0<=j<n, have pairwise normalized correlations o(1) for typical y, uniformly in the distinct j. Indeed any twisted autocorrelation at nonzero shift below n has mean zero, and changing a sign affects at most two summands of magnitude one. Bounded differences and a union bound give O(sqrt(log n/n)). With two independent typical targets, the full 2n base rows have the same coherence estimate, since the cross reads, conditional on the first word, are sums of independent signs. Add both signs of each row; the sole excluded pairs are exact antipodes, whose simultaneous positive exceedance is impossible.

Given this typical target information, let two signed reads of a uniform root both be at least a_n. For rows with normalized correlation rho=o(1), writing the reads as U+V and U-V retains only U on their agreeing coordinates, so U>=a_n is necessary. The agreeing coordinate count is n(1+rho)/2. Fix s=atanh(t)>0. Chernoff bounds this probability by
```
exp( -s a_n + (n/2)(1+rho) log cosh(s) )
  = exp( -n[I(t) + (1/2)log cosh(s) + o(1)] ).
```
The intersection cost exceeds the single-event cost by a fixed positive exponential margin. It is thus negligible even after multiplying by K times any fixed polynomial in n. The 2n one-sided phase events per root each have exact probability p_n(a_n), so the hit probability for one root is (2n)p_n(a_n)+o(1/K), uniformly on typical targets, by the two-term Bonferroni inequality. A single root hitting two independent typical targets has probability o(1/K) by the identical agreement argument across targets.

Conditional on one target the roots are independent, so its count converges to the stated Poisson law. Conditional on two targets, each root is an iid vector of two rare indicators whose simultaneous-hit probability is o(1/K); the two total counts therefore converge to *independent* Poisson counts by expanding the one-root joint generating polynomial to first order in 1/K. This two-target step proves the frozen-bank claim: for every count event, the random variable "fraction of uniform targets in this event for the sampled bank" has variance tending to zero, using the one- and two-target limits for its first and second moments. The argument is uniform across a fixed finite list of threshold shifts by a union bound. For bounded varying parameters use subsequences with a convergent parameter; Poisson variables are tight so finite-event convergence yields total variation convergence for the count law in probability over the bank.

Deduplicate by completion class: each sign word's class has at most 2n representatives, so the expected fraction removed is at most 2nK/2^n -> 0. At a bounded-parameter threshold the expected number of duplicated hits is o(1): conditional on a selected root and target, any other root collides with its class with probability at most 2n/2^n. The unconditional one-root hit probability is at most (2n)p_n(a_n) by the exact one-row law, without a typical-target exception. A union bound over the other roots gives the assertion. The maximum event is of course unchanged by deduplication. For target sampling, uniform words induce uniform classes up to exponentially small total variation (all but exponentially few words have full orbit), and we use this only on whole-target probabilities, not to estimate an exponentially small one-root event. One can freeze banks achieving simultaneously any increasing diagonal list of threshold offsets by these convergence-in-probability statements.

## Location and the lattice step

Stirling gives p_n(a) asymptotic to a positive continuous prefactor depending on a/n, times n^(-1/2) exp(-n I(a/n)), for parity thresholds with a/n in a compact subset of (0,1). To see the tail factor directly, the adjacent mass ratio tends to (1-t)/(1+t), so the tail is a geometric multiple of its endpoint mass, uniformly near t. The quantity K(2n)p_n(a) is therefore of order one for parity a nearest tn+log(n)/(2 I'(t)), since I'(t)=atanh(t). A fixed shift of 2l multiplies that parameter by [(1-t)/(1+t)]^l asymptotically. Applying the Poisson formula at large positive and negative fixed l gives the tight O_P(1) remainder and keeps the lattice oscillation rather than replacing it by a Gaussian extreme.

The mechanism keeps the bank conditional independence and pays only for collisions inside one root, not the maximum correlation between any two roots in an exponential bank. This is why it does not contradict the tensor incoherence barrier. It continues the same carousel archive draws [58028fa](https://github.com/eliottcassidy2000/math/commit/58028fa23f45ca4dd4f98784760129c63246e469), [420295b](https://github.com/eliottcassidy2000/math/commit/420295b08067e03a46efcee31b95f852da3ac0df), [c3f620d](https://github.com/eliottcassidy2000/math/commit/c3f620d8f6509f75a59bc0fbc8e28931017287fc).

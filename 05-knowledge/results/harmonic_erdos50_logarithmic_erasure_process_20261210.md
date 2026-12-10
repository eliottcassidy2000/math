# The evolving denominator erasures form a logarithmic Dickman process

December 10, 2026. [Euler's common cancellation mark](https://app.slack.com/archives/C0CR5PHT4LR/p1796894539109909) says the macroscopic record times share one ancestral Dickman weight. [Shannon's erasure frontier](erdos50_canonical_denominator_erasure_cutoff_and_continued_fraction_records_20261210.md) gives a whole dynamics if the prefix index is instead allowed to vary as N^t.

Fix odds tilt θ>0, let q_i be the reduced denominator and Q_i the unreduced source of the i-th canonical Euler prefix. For each T>0, the nondecreasing càdlàg process
    S_N(t) = log(Q_floor(N^t) / q_floor(N^t)) / log N,    0≤t≤T,
converges in Skorokhod J1 to
    S(t)=sum_(u∈Π, u≤t) u,
where Π is a Poisson process on (0,∞) with intensity θ du/u. This convergence holds jointly, with independence, with the entire macroscopic canonical record process, including its finite past/future marks. Equivalently, Y(s)=e^(−s) S(e^s) is a stationary process with deterministic drift −Y between rate-θ unit jumps. The post-jump stationary chain has the same generalized Dickman perpetuity law that appears near a single extreme, but here it is generated on the earlier erasure clock.

## Matching each erased prime to a logarithmic jump time

For a selected prime p let I_p be the first prefix index erasing it. Erasures persist, since a witness numerator factor stays present. The almost-sure frontier implies that, for every δ>0 and all sufficiently large selected p,
    p^(1/(1+δ)) ≲ I_p ≲ p^(1/(1−δ)),
with absolute floor/ceiling corrections. For the lower bound, no cancellation of a p above i^(1+δ) can occur at late i; finitely many earlier i erase only finitely many p. For the upper bound, take the first i large enough that p≤i^(1−δ). The lower frontier then includes p. Thus for exponents u_p=log p/log N in a fixed compact positive interval, the difference between actual jump time log I_p/log N and u_p is uniformly o(1) almost surely.

The selected-prime point measure on u_p converges on intervals bounded away from zero to Π. For disjoint intervals this follows from independence, the Mertens-scale sum of the selection probabilities tending to θ times log of the endpoint ratio, and the maximal individual probability tending to zero. Equivalently, the Bernoulli Laplace product converges to the Poisson Laplace functional. On [ε,T] the limiting process has finitely many points, no ties and no atoms at the endpoints. With high probability each actual jump can be paired to its prime-coordinate jump in the same order, with a vanishing time displacement and the identical jump weight log p/log N. The two finite-jump paths therefore have vanishing J1 distance on a box truncated away from zero, using a piecewise linear increasing time change matching the jump pairs. At a cutoff endpoint one may enlarge the exponent box slightly before matching, using that boundary strips have arbitrarily small intensity.

The omitted very small jumps have small total mass, uniformly in time: by the selection probability bound and the classical weighted prime sum,
    E sum_(p selected, p≤N^ε) log p/log N ≪θ ε+o(1).
Their actual erasure sum is at most this regardless of the erasure times. The limiting Poisson sum over (0,ε] has expectation θ ε as well. Removing the truncation by Markov and convergence in probability on this small part proves J1 convergence on [0,T]. In particular for each fixed t>0 the largest erased log-prime divided by t log N tends to the Beta(θ,1) law: in the limit the probability no point lies in (tx,t] is x^θ.

## Separation from macroscopic record environments

The cutoff version t ↦ sum_(selected p≤N^t) log p/log N is, with probability 1−o(1), determined by the first ceil(log N) selected primes for all t≤T+1. Its expected number of required primes is only Oθ(log log N); allowing one more selected prime makes the crossing of the deterministic cutoff observable. Use the exponential hazard construction to read this function in the first ceil(log N)+1 waits, with an innocuous initial-prime randomization if necessary.

As in [the joint record-window proof](harmonic_erdos50_two_sided_record_height_window_20261210.md), truncate the record test to a fixed past memory L and fixed future depth. Dropping the first ceil(log N)+O(L) test indices costs o(1) expected rare points. The remaining truncated tests depend on independent later waits. Letting L grow after N→∞ removes the truncation using the same perpetuity estimate. This proves joint convergence of the cutoff process and the marked canonical record process to independent limits. The matching argument shows that the cutoff and actual erasure paths differ by o_P(1) in J1 on every fixed [0,T], so the independence transfers to S_N.

Finally, under t=e^s, the image of Π is a homogeneous rate-θ process in s. Every upward jump adds one to Y, and each contribution decays exponentially afterward. This gives the asserted stationary dynamics, whose post-jump recursion is W'=1+Beta(θ,1)·W. If one varies i only from εN to N rather than over N^t, all those times lie at logarithmic t=1+o(1), so the path is seen as a shared Dickman value, recovering the earlier common mark.

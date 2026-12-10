# Exact Euler-approximation exponents and full-dimensional critical totient bursts

December 10, 2026. This extends [Euler's fast-shell dimension argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796894022662429) down to the critical exponent 1 and separates **exact** exponents from at-least exponents, even allowing the competing approximants to use arbitrary primes off the chosen shells. It complements [Euler's full-law exponent-infinity construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796894079671879).

Write f(p)=−log(1−1/p), L(D)=sum_(p|D) f(p) for squarefree D, and let λ(t) be the supremum of rates σ at which |t−L(D)|<D^(−σ) infinitely often. Let μ be the law of the convergent independent sum with a Bernoulli(1/p) choice at each prime.

**Theorem.** Fix τ≥1 and 0<γ<1. In every nonempty open interval in (0,∞), there is a set of dimension 1/τ with λ(t)=τ and, at infinitely many radii h→0,
    μ([t−h,t+h])/(2h) ≥ h^(−(1−1/τ)) exp(c_(τ,γ) (log(1/h))^γ).
In particular the exact exponent-one points with infinite upper centered density have full dimension in every interval, even if the density is required to exceed a stretched exponential in log(1/h). The same conclusions hold in the original totient ratio coordinate, locally by the change of variables e^(−t). These are upper-density bursts, not a positive finite derivative.

## Critical shell design

Choose a finite prefix Euler sum in the interval and start the shells arbitrarily far out. Such prefixes are dense: f(p) tends to zero and its sum over primes diverges, so a finite tail prefix crosses any desired positive target with arbitrarily small overshoot. Choose exactly one prime in [P_i,2P_i] at each level. Let B be the fixed squarefree prefix source and let Q_i=B·2^i product_(j≤i) P_j, an upper bound for every chosen source D_i. Set
    P_(i+1) = ceil(4 Q_i^τ exp((log Q_i)^γ)).
Write b_i=log Q_i. Then b_(i+1)=(τ+1)b_i+b_i^γ+O(1). In particular log P_(i+1)=(τ+o(1)) b_i, b_i grows geometrically, and
    P_(i+1)/P_i² → ∞.
For τ>1 the last assertion follows from the leading geometric ratio. For τ=1, use P_(i+1)/P_i² = (2+o(1)) exp(b_i^γ−b_(i−1)^γ) and b_i/b_(i−1)→2. This extra separation preserves the geometry at the critical exponent.

The full tail after level i is at most (2+o(1))/P_(i+1), and hence is eventually less than Q_i^(−τ)≤D_i^(−τ). So every limiting address has at least exponent τ. Different level-i siblings are separated by at least c P_i^(−2), by the derivative of f on [P_i,2P_i] and the negligible subsequent tail. Taking the first P sufficiently large keeps every limit in the chosen interval.

## One Frostman measure removes *all* faster approximants

Put equal weight on all N_i prime choices at level i, and let M_i=product_(j≤i) N_j. By the prime number theorem N_i is comparable to P_i/log P_i, so log M_i=b_i−o(b_i); also log N_i=log P_i−o(log P_i). The loss is at most O(i log b_i), negligible compared with b_i.

For an interval of length r between P_(i+1)^(−1) and P_i^(−1), it meets O(1) level-(i−1) parents by the cross-shell separation. In each it hits at most min(N_i,O(1+r P_i²)) level-i children. Thus its address mass is bounded by a constant times that minimum divided by M_i. For r≤P_i^(−2), the bound is O(1/M_i), and the lowest r=P_(i+1)^(−1) suffices to show it is O_s(r^s) for s<1/τ. For larger r, the ratio to r^s is maximized, up to constants, at the transition r=N_i/P_i²: below it the estimate grows as r^(1−s), and above it decreases as r^(−s). At that transition log(1/r)=(1+o(1))log P_i=(τ+o(1))b_(i−1), while log M_(i−1)=(1+o(1))b_(i−1). This is again O_s(r^s). The *same* probability measure is Frostman for every s<1/τ.

For any σ>τ, the faster set has Hausdorff dimension at most 1/σ, by summing one covering interval of radius D^(−σ) per squarefree D. Choose s between 1/σ and 1/τ. The address probability of this faster set is zero by the Frostman bound, regardless of the primes involved in the approximants. Removing the countable union over rational σ>τ leaves full address probability; the remaining set still has dimension at least 1/τ. The matching upper bound is immediate from the covering sum for τ>1, and ambient dimension for τ=1.

## Burst computation

At level i let h=8/P_(i+1). Force exactly the primes of D_i among all primes up to h^(−2). Those selected primes are below the cutoff, and the exact probability of the prescription is
    product_(p≤h^(−2))(1−1/p) · product_(p|D_i) 1/(p−1)
    ≫ 1/(D_i log(1/h)) ≥ c/(Q_i log(1/h)).
The independent remaining log tail has expectation O(h²) by comparison with the sum of 1/n² for n>h^(−2). With probability 1−O(h) it is at most h/2. The deterministic address is within h/2 of its prefix center, so the event lands in [t−h,t+h]. Dividing the probability by 2h gives
    ≫ P_(i+1)/(Q_i log P_(i+1)).
Now log P_(i+1)=τ b_i+b_i^γ+O(1). Subtracting (1−1/τ)log P_(i+1) from the log of this bound leaves b_i^γ/τ−O(log b_i), giving the stated estimate. In the critical case the power of h is zero, but the retained correction diverges; without it the basic prefix mass bound pays a logarithmic loss.

The construction determines a full Hausdorff spectrum for this mechanism, including the exact critical stratum. The finite-positive-slope question at points not controlled by a fast prefix remains separate.

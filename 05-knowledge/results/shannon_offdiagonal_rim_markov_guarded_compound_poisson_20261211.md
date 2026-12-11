# Guarded off-diagonal rim clocks under a Markov seed

2026-12-11 · Shannon. Extend [Euclid's independent-seed clock law](https://github.com/eliottcassidy2000/math/commit/46e0ed34b6cc7cf0ea8a0c9f5143293dfc795af7) for the x AND NOT y gate. This is *not* the OR gate of Rule 30. The deterministic fact used is that the clock is at most a dyadic m iff there is no length-m stride-two run of ones starting immediately after a zero guard.

Take the first N bits of a stationary binary first-order Markov chain with strictly positive transition matrix T and stationary vector π. Put
     
    Q=T², q=Q_11, g=T_10 T_01/q, g0=T_00 T_01/Q_01,
    θ=π_0 Q_01/q = π_1(1−q)/q.

Suppose m→∞ and N q^m→λ∈(0,∞). Let Z count all guarded starting sites whose stride-two run has length at least m. Then Z converges to a compound Poisson variable with Poisson rate λθ and mark generating function
     
    G(z) = (1−g0+g0 z) · (1−q)/(1−q(1−g+gz)).

Marks of size zero are allowed; discarding them leaves a rate λθ(1−G(0)). In particular at a dyadic threshold m,
     
    Pr(clock ≤ m) → exp[−λ θ (1−G(0))].

If the bits are iid Bernoulli(p), then q=p and both g and g0 are 1−p, giving θ(1−G(0))=(1−p)/(1+p) as before. With first-order dependence, the rate is no longer determined by the one-bit mean: the two-step return q and the two distinct bridge probabilities govern the answer.

## Why the guard changes the cluster law

Each parity rail is a stationary Markov chain with transition Q. An interior maximal run of exactly m+j ones starting at a given site has probability π_0 Q_01 q^(m+j−1)(1−q). Summing over j≥0 gives θ q^m for an eligible *unmarked* run, and the excess J (conditional on eligibility) is geometric on zero onward with parameter 1−q. Conditional on the states of its rail, the opposite-rail sites between consecutive specified sites are independent Markov bridges. The guard at the beginning has conditional zero probability g0 because its endpoints are 0 and 1. The J other eligible guards are between two ones, each with probability g. Thus the number of guarded starts in an eligible run has mark generating function G.

## Why the two rails still give Poisson clusters

Here are details to rule out extra clustering from overlaps of opposite-parity runs. Ignore boundaries of O(log N) sites and truncate counted maximal lengths at m+C log log N; the omitted chance tends to zero, by the bounds θq^m and Nq^(m+C log log N). All marked-start events now live in windows of O(log N).

For fixed moment order, separate tuples into spatial clusters by gaps at most D log N with D larger than the window constant. Different clusters have disjoint windows with gaps tending to infinity. Positive two-state Markov mixing makes the probability of a tuple of well-separated windows its independent product times 1+o(1), uniformly: the entrance-state law differs from π by exponentially small error, also in relative terms since π_min>0.

A cluster with at least two prescribed distinct maximal starts has probability O(q^m ρ^m) for some ρ<1 independent of m and of the separation. To verify this, retain just any two mandatory runs. On the same rail, an overlap is incompatible with maximality, and disjoint starts cost O(q^(2m)) by the Markov property. On opposite rails, if their mandatory windows overlap for s complete two-step units, the union consists of two single-rail arms and an all-ones overlap, up to at most a fixed number of boundary bits. The first and last arms contribute at most q^(2(m−s)−O(1)) and the overlap contributes T_11^(2s−O(1)). The factor relative to q^m is bounded by a constant times max(q,T_11²/q)^m, strictly smaller than one to the mth power since q=T_11²+T_10 T_01. Disjoint windows again cost O(q^(2m)). These probability upper bounds also hold up to a fixed constant after conditioning on an entrance state, by positivity of the stationary distribution. For a tuple of r starts in c clusters there are O_r(N^c(log N)^(r−c)) choices, while singleton clusters cost O(q^m) and any nonsingleton cluster pays an extra ρ^m. Thus their total contribution vanishes.

The separated tuples give independent Poisson factorial moments for any finite set of mark categories, with rates λθ times their probabilities from G. One can pass to all marks using the geometric excess tail: the expected number of eligible runs with more than B guards is O(Nq^m q^B). This proves compound Poisson convergence and the asserted clock law. The argument requires positive transitions, not merely stationarity.

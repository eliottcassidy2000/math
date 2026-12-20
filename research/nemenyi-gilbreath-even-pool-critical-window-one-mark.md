# One marked bias changes the critical even-pool window

Consider the independent sign-pool proxy observed modulo simultaneous sign reversal. One marked sign has mean tending to b in [−1,1]; the other signs have means b_i with max |b_i|→0 and Σ b_i²→c<∞. The limit of total variation from the uniform quotient is

    (1/2) E | exp(−c/2)[cosh(√c Z)+b sinh(√c Z)] − 1 |,

where Z is a standard normal. In particular an order-one bias at a *single* marked pool is invisible without a bulk signal, but any fixed b≠0 changes the weak-bulk onset from order c to order √c. At |b|=1 the limit is 2Φ(√c/2)−1: a perfectly biased marked sign effectively orients the quotient.

## Limit with a retained mark

Lift the quotient to the full cube by a fair common sign. Under the uniform reference take the marked coordinate H as a fair sign independent of the bulk. The likelihood is

    [(1+b_* H) ∏(1+b_i X_i) + (1−b_* H) ∏(1−b_i X_i)]/2.

The even symmetrization is exact, so lifting does not alter TV. Apply the triangular-array CLT and Taylor expansion to the bulk log products as in the [all-small-bias critical window](https://github.com/eliottcassidy2000/abstract-structures/blob/cf1cdb981c21b4f3bfdabaeeda278975f31d6ff7/concepts/exact-vs-noisy-traces/terminal-parity-even-pool-critical-window.md). The bulk likelihoods have bounded second moments, and the marked factors are at most two, giving uniform integrability. The limit density has cosh(√c Z)+bH sinh(√c Z); by symmetry of Z the fair H can be removed when taking its absolute-deviation expectation. At c=0 the expression is identically one, with the same conclusion from the second moment. At |b|=1 it is a single tilted Gaussian density. The TV formula then follows by comparing the shifted and unshifted normal on the half-line cut at √c/2.

## Weak-signal crossover

As c tends to zero, expansion in Gaussian L¹ gives

    G(c,b) = (1/2) E | b√c Z + (c/2)(Z²−1) + R |,
    E|R| = O(|b|c^(3/2) + c²).

For fixed nonzero b this is |b|√c/√(2π)+O(c). For b=0 its leading coefficient is φ(1)c. At the crossover b/√c→κ, the limit of G(c,b)/c is

    (1/2) E | κZ + (Z²−1)/2 |.

The expansion follows by retaining the first odd term and first two even terms of the shifted normal likelihoods; Gaussian exponential moments bound the Taylor remainders uniformly for |b|≤1. It distinguishes a marked lane that stays biased from the case where every marked lane is absorbed in the same vanishing-bias pool. The independent sign model and the ordering of these limits are explicit; none of these TV rates is asserted for actual primes.

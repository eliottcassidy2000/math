# Collatz height-adaptive fibers: optimize the logarithmic gain

The [height-adaptive distinct-endpoint bound](https://github.com/eliottcassidy2000/math/blob/a00e92698bda7211663e12cc0951f64ddc2/research/shannon-collatz-uniform-bounded-carry-by-height-adaptive-fibers.md) and [growing lookahead](https://github.com/eliottcassidy2000/math/blob/5f7b27240c3d9ad83cb7289740793c67c9980e8d/research/littlewood-principia-collatz-odd-merge-harmonic-margin.md) remove the logarithmic carry cost. This refines the count itself. Uniformly in a finite distinct-state segment or a simple cycle, the number of odd states at most X is
```
O(X^θ / (log X)^κ),   θ = .9653844417…,  κ = .3562065654….
```
Hold the halving cutoff at floor(log₂ X), and vary the *lookahead depth* by a negative log-log shift. This differs from varying both cutoff and depth on the same fixed-ratio rail. It improves the logarithmic gain at the same leading power. No sharpness for actual orbits is claimed.

## Exact counts on the two sides of the split

Write L=floor(log₂ X), F for the accelerated odd map, and r for lookahead. Omit at most r odd states at the end of a segment; for a simple cycle use the endpoints cyclically and omit none. The other named F^r-endpoints are distinct. Any starting state x≤X whose r-step total valuation exceeds L therefore contributes an endpoint in the integer interval
```
[1, 3^r X/2^(L+1) + (3/2)^r − 1].
```
Here the second term bounds the affine correction by replacing every valuation by 1. Thus there are O(3^r) such states.

The other states occur in the exact dyadic parity cylinders. A length-r valuation word totaling j determines one residue mod 2^(j+1), so its number of representatives ≤X is at most X/2^(j+1)+1. There are binom(j−1,r−1) words. Consequently the low-side count is at most
```
Σ_(j=r)^L binom(j−1,r−1)(X/2^(j+1)+1).
```
If L/r tends to a fixed a<2, both the weighted and unweighted sums are dominated by their last terms: the ratio backward in the weighted count is 2(j−r)/(j−1), bounded by a fixed constant less than one. Since X/2^L lies in [1,2), the low side is O(binom(L,r)). No independence of the actual orbit is used.

## Balancing the polynomial prefactors

Use natural logarithms, put H(a)=a log a−(a−1)log(a−1), and define a∈(log₂3,2) by H(a)=log 3. The solution is unique since H is strictly increasing. Write
```
d = 1/[2(log 3 − log(a−1))],
r = floor(L/a − d log L),
θ = log 3/(a log 2),
κ = d log 3.
```
The high side is O(X^θ L^−κ). At r=L/a, the exponent of binom(L,r) is rH(a)=(L/a)log 3 and its Stirling prefactor is L^−1/2. The derivative of that entropy exponent with respect to r at fixed L is log((L−r)/r)=log(a−1). Moving r by −d log L therefore multiplies the low-side bound by O(L^(−d log(a−1))); the second-order Taylor error is O((log L)^2/L). Since −1/2−d log(a−1)=−κ, the two sides match. The O(r) discarded positions are negligible. Bisection gives a=1.64179412077…, θ=.965384441732…, κ=.356206565395….

The reciprocal contribution of odd inputs at height ≥Y in any such segment is consequently O(Y^(θ−1)/(log Y)^κ) for Y≥3, by summing dyadic bands. This only sharpens the rate in the approach to the bounded correction. The parity-deficit criterion still forces a repeat under the previously stated hypotheses, not a proof that a general trajectory meets them or a ban on nontrivial cycles.

## Exact upper rate for the fixed-depth representative densities

For the [canonical representative density δ_r](https://github.com/eliottcassidy2000/math/blob/6341c91a72b98b0eda98bae0dbbe0eab0cfe082e/research/weil-principia-collatz-deep-inverse-fiber-reciprocal-bound.md), fix r and let X go to infinity. Split at j=ar instead and use the same named-endpoint bound. For the low side, the composition estimate and Stirling give O(r^−1/2 exp(−γr)), where γ=a log 2−log 3>0. The high side is O(exp(−γr)). In particular
```
δ_r = O((3/2^a)^r),   3/2^a=.9613731257….
```
A prefactor can also be obtained here. Use j=floor(ar+q log r) with q=1/(2H'(a)) and H'(a)=log(a/(a−1)). The high side then gains r^(−q log 2); the low side gains r^−1/2 times r^(q(H'(a)−log 2)) after the threshold shifts. The powers match, giving
```
δ_r = O((3/2^a)^r r^(−log 2/(2 log(a/(a−1)))).
```
These are upper bounds, not the true asymptotic rate of δ_r. Dropping the residue-count rounding term is legitimate here only because X→∞ first at fixed r.

## Three archive mechanisms

* [Same-address Collatz budget](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf): use distinct endpoints as names for exactly the expensive prefixes, not a probability claim for an orbit.
* [Tilted endpoint model](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md): retain the polynomial correction before balancing costs; here Stirling's factor changes the optimized lookahead by log log X.
* [Exact neighboring cut layers](https://github.com/eliottcassidy2000/math/blob/c855e748d18e8748aec0e2ec44657ff1b5d47582/research/weil-two-hidden-pairs-eventual-two-layer-optimum.md): selecting depth near a crossing requires accounting for the sampled grid and each side's constant-order rounding. Floors here alter only constant multiplicative factors.

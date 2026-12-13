# Signed-port reconstruction: an exponential bound in the number of feedback rounds

Consider a hidden ordered chain of r names between two already signed anchors. A batch of new signed marks reveals the ordered marks and sets of unmarked names between them, not the order within those sets. Require zero-error completion, and measure the least fixed mark budget achieving worst-case probability at least a fixed eta in (0,1). The [full-feedback law](https://github.com/eliottcassidy2000/math/blob/be9a50cbe1a7a69c04a295f770bd9da2b1905eb4/research/tree_signed_port_adaptive_minimax_budget_law_20261213.md) has leading fraction 2/3. Below B counts batches of new marks (not the original two anchors).

For every fixed B>=2, the B-batch budget fraction is bounded above, up to o(1) as r→∞, by
```
2/3 + (4/3) 12^(-3/4) (2/3)^(3(B−2)/4).
```
This bound shows exponential convergence to the unrestricted fraction as the number of batches increases. It is not a claim of a sharp B-batch fraction for every B.

## Policy and potential

1. Mark each name independently with probability p.
2. In each of B−2 subsequent batches, choose one uniformly random pivot independently in each gap of size at least two.
3. In the final batch mark all but one name in each nonempty gap.

An infinite or unrestricted randomized-pivot process leaves an expected U(h) names unqueried inside an initial gap of size h, with U(0)=0, U(1)=1, U(h)=(h+1)/3 for h>=2. This follows also by substituting in the uniform-pivot recurrence. The loss incurred by replacing all future pivots with the last batch is U(h)−1 on a nonempty gap, bounded by h²/24: for h>=2 this is (h−2)/3 <= h²/24, equivalent to (h−4)^2>=0. Empty gaps have zero loss.

Use the potential sum h² over nontrivial gaps (including singletons instead only enlarges the upper bound on loss). When a gap h>=2 is pivoted, its two child sizes have expected sum of squares (h−1)(2h−1)/3 <= (2/3)h². If we discard children of size one, they have zero future loss and the same bound remains valid. Thus the expected residual loss after l=B−2 pivot batches is <=(2/3)^l times the original expected sum of gap squares divided by 24.

## The first batch only costs order p cubed in eventual savings

Write q=1−p. Away from endpoints the density of size-h gaps is p² q^h. Exact Bernoulli windows give the same expected sum to within O_p(1) endpoint and finite-length error (here p is a fixed parameter). The two identities needed are
```
p² sum_(h>=1) q^h U(h) = (1−p³)/3,
p² sum_(h>=1) q^h h² = q(1+q)/p <= 2/p.
```
In the first identity the singleton exception U(1)=1, rather than 2/3, cancels what would otherwise be an order-p² loss. Therefore the fraction saved by the policy is at least
```
1/3 − p³/3 − (2/3)^l/(12p) − o(1).
```
Take p=12^(-1/4)(2/3)^(l/4). The two loss terms add up to (4/3)p³.

## Turning the mean into a worst-case confidence guarantee

The rule's distribution is the same for every underlying order: the initial marks are Bernoulli by name, and subsequent choices can be implemented by independent continuous priorities for each site in each round. The first-stage gaps are renewal blocks with exponentially decaying lengths at fixed p. The total savings is a sum of independent block rewards conditional on the block lengths, each bounded by its initial gap length. Equivalently, truncate initial gaps at a fixed radius, use the law of large numbers for finite-dependent bounded local rewards (charge each reward to its initial left mark), and let the radius tend to infinity; the discarded expectation per site is bounded by an exponentially decaying geometric tail. Endpoint gaps vanish in the limit. Thus the saved fraction concentrates at its limit. Set a fixed budget an arbitrarily small linear amount above the displayed upper bound, and abstain rather than guess if it would be exceeded. This gives zero-error completion with probability tending to one, uniformly in the hidden order. The full-feedback law gives the matching limiting lower fraction 2/3 as B grows.

This estimate is about feedback batches and exact law probes, not repeated noisy single-orientation observations.

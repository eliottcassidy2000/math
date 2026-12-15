# Positive frieze completion: exact hardness and a deterministic approximation scheme

Given a complete prime list with multiplicity for N, assume N is composite. The smallest positive polygon whose marked diamond is N−1 has size

    V*=1+d*+N/d*, where d*=max{ d : d divides N, d²≤N }.

The exact sum-budget problem is [randomized NP-hard even with the factorization supplied](https://github.com/eliottcassidy2000/math/blob/205846b88bd3ef9381665a0e1a3a66f1741b3e16/research/positive-frieze-polygon-budget-balanced-factorization-randomized-hardness.md). This note supplies a deterministic fully polynomial approximation scheme, implemented entirely with integer arithmetic. It adapts the list-trimming idea of [Ibarra and Kim](https://doi.org/10.1145/321906.321909), without evaluating logarithms or factoring additional integers.

## The marked divisor ledger

Let m be the length of the supplied prime list, with multiplicity. For 0<ε≤1 use k=ceil(2m/ε), r=1+1/k. Start with the one-entry list {1}. For each factor p, merge the list with its p-multiple, deleting entries x with x²>N. Sweep in increasing order, keeping a candidate x only if x>r times the last retained entry. Comparisons are integer comparisons kx>(k+1)y. A retained value always divides N, and its complement is computed exactly.

After i factors, each achievable d≤√N has a retained representative x≤d with d/x≤r^i. For a product using the new factor, multiply the previous representative by p; for a product not using it, leave it as is. In either case the candidate stays on the permitted side of √N, and the sweep loses at most a further factor of r. To guarantee nontrivial output legs (which may be equal), replace the final largest representative by its maximum with the least prime factor p_min. For composite N, p_min≤√N.

Adjacent retained entries differ by a ratio greater than r, so a list contains O(k log N) entries; there are m merges on O(log N)-bit names, with integer comparison factors of O(log k) bits. On output write a=d*/x∈[1,r^m]. Since x≤d*≤√N,

    1+x+N/x ≤ a(1+d*+N/d*) ≤ (1+ε)V*.

The last step uses r^m≤exp(ε/2)≤1+ε for 0<ε≤1. Retain the output divisor itself, not just its objective, so the two fan orders and an actual succinct positive-polygon construction remain available. Explicitly listing the polygon can take exponentially longer than computing its two fan lengths.

## The tighter near-balanced bound

With Δ*=log(√N/d*)≥0 and η=m log r, the output has log imbalance at most Δ*+η. Its exact sum is 2√N cosh Δ. In particular for a square N the *sum* error factor is at most cosh η, not exp η, and a target relative error ε then permits k=O(m/√ε) instead of O(m/ε). More generally the additive normalized excess is bounded by cosh(Δ*+η)−cosh Δ*. This is the same signed-coordinate geometry as [the earlier two-fan defect and quantified frieze](https://github.com/eliottcassidy2000/math/blob/70a56b211e880b9d827df39ddb0b5dd21c1a3ea7/research/frieze_wedge_factoring_and_quadratic_polynomial_hierarchy.md), but now there is a constructive ledger of achievable points without enumerating all divisor combinations.

If an instance promises either V*≤B+1 or V*>(1+ε)(B+1), compare the returned valid V to (1+ε)(B+1). Without that gap the algorithm makes no exact-decision claim. This concerns a single existential completion with known factors, not a strategy for a quantified game. Nor do integer representatives for one real ordering provide the simultaneous marked and height-bounded sections required by Project 11.

Replay: 1,600 full enumerations for lists of 1–10 factors at four trimming parameters checked the exact inequality k^m d*≤(k+1)^m x; 496 returned a strictly smaller representative before any optional p_min normalization.

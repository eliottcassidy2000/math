# The full Witt bank has an exact eventual interaction arity

A tap at positive degree j has invisible coefficient capacity of valuation cost c(j)=max(0,k−v_p(j)). At cutoff D, a subset has a potentially nonvanishing joint term modulo p^k precisely when its degree sum is at most D and its total cost is at most k−1. This is the budget in the [physical cut theorem](https://github.com/eliottcassidy2000/math/blob/d22d09abd3c425801cc8f1bf837b5c03d978195c/research/rh-witt-tap-common-cut-bound-and-valuation.md) and in the [common phase bank](https://github.com/eliottcassidy2000/math/blob/3740ec6ca6e1b32cb11f2d38c2c8d40ab4f1e35a/research/rh-witt-global-phase-bank-beats-routing-obstruction.md). Here is a closed eventual formula for the entire bank, not only the unit taps.

Write P=p^k. Let C be the sum of the smallest k−1 positive degrees with v_p(j)=k−1 (C=0 for k=1). Explicitly
    C = p^(k−1) sum_{i=1}^{k−1} [i + floor((i−1)/(p−1))].
For every sufficiently large D, the maximum surviving interaction arity is exactly
    k−1 + floor((sqrt(1+8(D−C)/P)−1)/2).

**Proof and finite threshold.** For a given target order r≥k−1, the least possible degree sum is eventually
    C + P (r−k+1)(r−k+2)/2.
There can be at most k−1 positive-cost taps, each costing at least one. If there are k−1 then each has valuation k−1, so the cheapest such bank takes the above k−1 smallest and the r−k+1 smallest unit taps P,2P,… . Any bank with fewer positive-cost taps pays for at least one more unit tap. Its degree sum is at least the sum of the r−k+2 cheapest unit taps (already more expensive than the proposed choice as soon as P(r−k+2)>C). This proves the claim with an explicit sufficient threshold. For k=1 there are no positive-cost taps and the same formula holds at every D. Solving the triangular inequality for r gives the asserted arity once the candidate r passes the stated threshold; r+1 then passes it as well. The arithmetic is entirely finite and takes no graph search.

For example at p=2,k=3 the two extra taps are 4 and 12, giving C=16. Once the formula's predicted arity is at least three, the strict sufficient threshold holds, and the maximum is 2 plus the largest r with 4r(r+1)≤D−16. At cutoff 80 this gives five interacting marks (4,12,8,16,24), of total degree 64 and total valuation cost two; six marks do not fit. This is a different statistic from the [one-rail erasure budget at the same cutoff](https://github.com/eliottcassidy2000/math/blob/4d8abfde36a4424dfe8126a0fea7257c0b0c61d7/research/rh-witt-odd-precision-one-rail-erasure-closed-form.md). The eventual additive k−1 term is the exact benefit of spending the p-adic budget on small lower-valuation taps; a pairwise conflict graph cannot read that higher-order budget. No analytic RH estimate is inferred.

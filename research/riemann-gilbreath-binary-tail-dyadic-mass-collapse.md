# Binary right-edge mass can collapse from N to one

The [moving binary-tail criterion](./lagrange-gilbreath-right-edge-binary-tail-renewal-mass.md) makes the mass of the tail, rather than its maximum, the quantity to control. The following deterministic example shows that a bounded positive gap alphabet, eternal binary entry at depth one, and arbitrarily large initial mass do not alone keep the mass large. This is a gap-tape countermodel, not a consecutive-prime counterexample.

Let N=2^k. Start with N+1 positive half-gaps in {1,2}, ending in 1, chosen so that the right edge beginning at the first difference has N ones. Such a tape exists: for a binary first-difference tape D with N entries, its j-th right-edge value is the binomial-XOR evaluation on the last j+1 entries. The coefficient of the leftmost of those j+1 entries is 1. Hence prescribe the entire right edge by solving for D from right to left. Then assign the half-gaps from right to left, starting with 1 and switching between 1 and 2 exactly at the 1s of D. Since all first differences are binary, all deeper differences are binary as well.

Append the same half-gap 1 repeatedly. Each step the new first difference is zero, and each deeper driver is the XOR of the preceding new driver and the old driver at the preceding depth. In a formal variable z indexing the edge from depth one, the update is multiplication by z/(1+z) over F2, truncated to the new edge length. Starting from the all-ones edge, after r such appends the polynomial is
```
z^r/(1+z)^(r+1) mod z^(N+r).
```
For r=N−1 the denominator is 1+z^N. Thus the unique 1 occurs at depth N−1 when measured from binary entry. The initial mass N has fallen to 1, even though every edge remains binary and the raw range never left {1,2}. For general r=2^j−1, j≤k, the mass is exactly N/2^j. The dyadic halving is literal, not a statistical model.

One extra positive half-gap 4 now produces an entering first difference 3. The old binary suffix has just one 1, so the terminal right-edge value is 2 by the same fold rule. All half-gaps including that final step lie in {1,2,4}; the example can be made arbitrarily long. Consequently neither a fixed amplitude cap nor a binary entry certificate and a large initial count give a renewal proof by themselves. What might still work for prime gaps is ruling out this type of coherent mass loss using restrictions on successive inputs or proving a moving lower bound on mass. The argument makes no such claim about primes.

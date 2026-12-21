# Terminal orders strictly divide the next, but any finite odd-prime bank misses heights

Use the [six exact terminal products](./euclid-split-ternary-terminal-fingerprint-and-timing-collisions.md) for the split p=3,e=1 timer. [Shannon](https://github.com/eliottcassidy2000/math/blob/47d4829ab845683e70ea7c9fb00f1de40e82a836/research/shannon-split-ternary-terminal-group-order-cubic-law.md) proved strictly increasing total order, and [Lagrange](https://github.com/eliottcassidy2000/math/blob/9d7f0a277a20439df413a4df57102ce5800e5175/research/lagrange-split-ternary-height-from-sylow-two-size.md) showed that even the Sylow 2-order recovers height. Here the orders form a strict **divisibility chain**. The full odd part also forms a strict chain; however *every finite selection of odd Sylow orders still leaves infinitely many timing collisions*.

Write f_b=|F_b|, s_b=|S_b|, and index a cycle by T=6(b−3)+2+r. For b≥4, the ratios between successive terminal orders, starting at r=0 and including the step from r=5 to the next b, are exactly
```
s_b,  2 f_b/s_b,  s_b,  f_b/s_b,  s_(b+1),  f_(b+1)/s_(b+1).
```
The rectangle-to-square ratio is (f_b/s_b=2^{2b-1}(2^{b+1}-1)). All six ratios are integers with odd part greater than one. Thus every prime valuation is nondecreasing, and the full odd part increases strictly by divisibility. The small cases give the same claim: let E be the exceptional completed 3×3 cocycle bank of order (e_0=2^{12}|GL_3(2)|²); then (f_3/e_0=120). The terminal orders for T=1 through 8, with the fixed J removed, are
```
e_0, f_3, f_3 e_0, 2 f_3², 2 f_3² e_0, 2 f_3³,
2 f_3³ s_4, 2 f_3³ f_4 .
```
Their ratios are again integers with odd part greater than one.

For the colliding pair T=6k+3 and T+1 with k≥1, the ratio strips to exactly (2^{2b-1}(2^{b+1}-1)), where (b=k+2). An odd prime ℓ distinguishes the pair by its Sylow order **iff** (operatorname{ord}_ell(2)) divides b+1. Given any finite set of odd primes, take b+1≡1 modulo the lcm of their multiplicative orders. Each order is greater than one, so none divides b+1, and none of their valuations changes across the pair. There are infinitely many such b. This establishes that the exact stopping time and any finite set of odd Sylow orders, even taken together, do not recover the seed. The entire odd part or the single Sylow 2-order does.

The phenomenon is specific to this timer family; it is an order fingerprint of ordinary complete endpoints, not a stronger claim about halting or equivalence to a conjecture.

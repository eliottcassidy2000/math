# Optimal distinct cubic Haar boards have a deterministic capacity staircase

2026-12-10. Complements the [random first-failure law](cubic_simultaneous_haar_first_failure_threshold_20261210.md) and [Gauss's distinct-sample coupon staircase](https://github.com/eliottcassidy2000/math/commit/634840d8ad3da7ba8b9e5c11af2c67e76fdf9bb9). Here the coefficients are chosen, not sampled.

Let \(S\) be a finite set of eligible primes (2, 3, and primes \(2\bmod3\)), and let \(m_B(S)\) be the smallest number of **distinct** coefficients in \([1,B]\) whose cubic sum has Haar output at every \(p\in S\). The local phase criterion requires separate coefficients witnessing exact valuations \(0,1,2\) at each such prime. For integer \(L\ge2\) and \(S\subset[2,B^{1/L}]\), write \(s=|S|\) and \(s_+=|\{p\in S:p>B^{1/(L+1)}\}|\). Then
\[
 \left\lceil\frac{3s_+}{L}\right\rceil\ \le m_B(S)\ \le\
 \left\lceil\frac{3s}{L}\right\rceil+\lfloor L/2\rfloor+1.
\]
In particular for fixed \(0<\alpha\le1/2\), \(y=B^\alpha\), and all eligible primes through \(y\), the optimal number is
\[
 \left(\frac3{\lfloor1/\alpha\rfloor}+o(1)\right)\pi_{\rm elig}(y).
\]
At the square ceiling this equals \((3/2+o(1))\pi_{\rm elig}(\sqrt B)\), versus the much larger random coupon requirement. For \(\alpha>1/2\), the eligible interval eventually contains primes \(>\sqrt B\), so it is impossible altogether.

## Necessity: one logarithmic budget per coefficient

At each of the \(s_+\) large primes, some coefficient has valuation exactly one and another valuation exactly two, requiring at least three total units of exponent. Each coefficient \(\le B\) has at most \(L\) total exponent units on primes strictly above \(B^{1/(L+1)}\); \(L+1\) such units would already make its value exceed \(B\). Sum the costs across coefficients. For the fixed-\(\alpha\) consequence, \(L=\lfloor1/\alpha\rfloor\) ensures \(1/(L+1)<\alpha\), so the excluded smaller primes are \(o(\pi_{\rm elig}(y))\). This uses only the fixed progression prime number theorem as in the first-failure note.

## Sufficiency: pack the 1- and 2-witnesses without merging them

Every prime supplies one item of width 2 (its square) and one of width 1 (itself). Put them in \(K=\lceil3s/L\rceil\) boxes of capacity \(L\), except for a bounded number of repairs:
1. Place the square items with at most \(\lfloor L/2\rfloor\) per box. There is enough room because \(3\lfloor L/2\rfloor\ge L\). Then choose \(s\) unit slots among the remaining capacities.
2. Order the unit primes and the unit slots. Try all cyclic shifts of the ordered prime labels into those slots. For a uniform shift, each slot sees every prime once; its forbidden square labels are the at most \(\lfloor L/2\rfloor\) in its box. The expected number of conflicts is therefore at most \(\lfloor L/2\rfloor\). Pick a shift attaining at most that many, and move any conflicted unit to its own singleton box.
3. Multiply the items in each nonempty box to obtain a coefficient at most \((B^{1/L})^L=B\). Unique factorization gives distinct coefficients: no valuation-one item or valuation-two item appears twice, and no coefficient merges the two items of the same prime. Add coefficient \(1\) to supply every valuation-zero witness.

This construction pays at most \(\lfloor L/2\rfloor+1\) beyond the packing volume, and is explicit. The staircase arises from the number of large valuation units a given integer can carry, not from the probability of seeing a rare square coupon. It is a deterministic synthesis of the two valuation roles.
